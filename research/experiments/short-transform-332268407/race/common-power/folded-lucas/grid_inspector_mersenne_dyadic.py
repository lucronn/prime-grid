"""Exact prime bit from a dyadic projection of the folded Mersenne subset row."""

import resource
from functools import cache
from itertools import pairwise
from time import process_time

from flint import arb, fmpz, nmod_poly

from grid_inspector_mersenne_foldsum import ll
from grid_inspector_mersenne_subset import cyclic_rows, square_row


def depth(p):
    if p > 11 and fmpz(p).is_prime():
        return (p + 3) // 4
    return max(3, p // 3 + 1)


@cache
def prefix_mask(h):
    """Return selected endpoints and the constant contributed by whole turns."""
    width = 1 << h
    length = width // 8
    orbit = [1]
    for _ in range(length):
        orbit.append(9 * orbit[-1] % (2 * width))
    assert orbit[-1] == width + 1
    kernel = [(a ^ b) >> h for a, b in pairwise(orbit)]
    assert sum(kernel) % 2 == 1
    poly = nmod_poly(kernel, 2)
    period = nmod_poly([1] + [0] * (length - 1) + [1], 2)
    common, inverse, _ = poly.xgcd(period)
    assert common == 1 and poly * inverse % period == 1
    endpoints = set()
    turns = 0
    for j, a in enumerate(orbit[:-1]):
        if inverse[-j % length]:
            for b in (a, orbit[j + 1]):
                turns ^= b >> h
                endpoints.symmetric_difference_update((b % width,))
    return sorted(endpoints), turns


def decision(bins):
    """Apply just the linear functional for the primality bit."""
    h = len(bins).bit_length() - 1
    endpoints, result = prefix_mask(h)
    prefix = 0
    start = 0
    for stop in endpoints:
        prefix ^= sum(bins[start:stop]) & 1
        result ^= prefix
        start = stop
    return result


def mask_checks():
    count = 0
    for h in range(3, 13):
        width = 1 << h
        endpoints, turns = prefix_mask(h)
        for d in range(1, 2 * width, 2):
            if d % 8 not in (1, 7):
                continue
            prefix_sum = sum((a * d + width - 1) // width for a in endpoints)
            answer = turns ^ (prefix_sum & 1)
            assert answer == int(d % width in (1, width - 1))
            count += 1
    print("Single-column checks", count)
    for h in (8, 10, 12, 14, 16, 18):
        endpoints, turns = prefix_mask(h)
        print(
            "Depth, available odd orbit, selected prefixes, constant",
            h,
            1 << (h - 3),
            len(endpoints),
            turns,
        )


def fold_bins(row, p, h):
    """Combine the canonical row by its low h address bits."""
    for g in range(p - 1, h - 1, -1):
        half = 1 << g
        row = (row & ((1 << half) - 1)) ^ (row >> half)
    return row


def small_replay():
    projections = checks = 0
    for p in range(3, 24, 2):
        m = (1 << p) - 1
        prime = int(fmpz(m).is_prime())
        assert ll(p) == prime
        begin = process_time()
        row = square_row(m)
        if p <= 13:
            assert cyclic_rows(m)[2] == row
        before = process_time()
        h = depth(p)
        bits = fold_bins(row, p, h)
        values = [(bits >> j) & 1 for j in range(1 << h)]
        answer = decision(values)
        elapsed = process_time() - before
        assert answer == prime
        print(
            "p, depth, bit, row ms, projection and readout us",
            p,
            h,
            answer,
            round((before - begin) * 1e3, 3),
            round(elapsed * 1e6, 3),
        )
        if p <= 17:
            # Check against contiguous intervals by a separate scan.
            max_depth = min(p, 10)
            packed = row.to_bytes((m + 7) // 8, "little")
            addresses = [j for j in range(m) if (packed[j // 8] >> (j % 8)) & 1]
            for g in range(3, max_depth + 1):
                size = 1 << g
                by_address = [0] * size
                by_interval = [0] * size
                for j in addresses:
                    by_address[j % size] ^= 1
                    by_interval[size * j // m] ^= 1
                assert by_address == by_interval
                projections += size
                if g >= h:
                    assert decision(by_interval) == prime
                    checks += 1
                if p == 11 and g == 3:
                    assert decision(by_interval) == 1 and prime == 0
    print("Bin checks and extra depth checks", projections, checks)


def prefix_floor(h):
    """First s with 8**s * (s+1)! >= 2**(h-1), even endpoints free."""

    def log_volume(s):
        return 3 * s + arb(s + 2).lgamma() / arb(2).log()

    low, high = 0, h
    while high > low + 1:
        mid = (high + low) // 2
        if log_volume(mid) < h - 1:
            low = mid
        else:
            high = mid
    # Verify the first passing integer with enclosing intervals.
    assert log_volume(low) < h - 1 <= log_volume(high)
    return high


def target():
    for p in (332192831, 332237683, 334424399, 500000117):
        h = depth(p)
        queries = prefix_floor(h)
        stream_bytes = queries * (h - 1) / 8
        print(
            "p, h, log2 orbit, minimum odd queries, us/query, packed TB",
            p,
            h,
            h - 3,
            queries,
            13.28e6 / queries,
            stream_bytes / 1e12,
        )


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (8, 9))
    start = process_time()
    mask_checks()
    small_replay()
    target()
    print("CPU seconds", process_time() - start)
