"""Exact vertical heights of parallel prime columns at row spacing 30,030."""

from collections import defaultdict
from itertools import combinations
from math import gcd, isqrt

import numpy as np

from prime_line_13 import GAP, START
from prime_thirteen import SIZE, RESIDUES, prime_grid
from structure import primes_through


def shapes():
    """Omit patterns for which a small divisor blocks an entire column."""
    for width in range(1, 6):
        for tail in combinations(range(2, 13, 2), width - 1):
            shape = (0, *tail)
            if all(len({x % p for x in shape}) < p for p in primes_through(13)):
                yield shape


def ceiling(shape):
    for height in range(16, 1, -1):
        sites = [i * GAP + x for x in shape for i in range(height)]
        if all(len({n % p for n in sites}) < p for p in primes_through(len(sites))):
            return height
    raise AssertionError(shape)


def column_bits(low=1, high=SIZE):
    """Pack consecutive rows of the original segmented grid into integer columns."""
    base, raw = prime_grid(low, high)
    columns = {}
    for first in range(0, raw.shape[1], 64):
        strip = np.unpackbits(raw[:, first:first+64], axis=1, bitorder="little")
        packed = np.packbits(strip, axis=0, bitorder="little")
        for j, bits in enumerate(packed.T):
            start = int(RESIDUES[8 * first + j])
            count = (high - base - start) // GAP + 1
            columns[start] = int.from_bytes(bits.tobytes(), "little") & ((1 << count) - 1)
    for start in range(1, 13):
        if start in columns:
            columns[start + GAP] = columns[start] >> 1
    return base, columns


def longest(bits):
    """Count the longest runs and return a bit for each of their starting rows."""
    if not bits:
        return 0, 0
    height = 1
    while bits & (bits >> 1):
        bits &= bits >> 1
        height += 1
    return height, bits


def horizontal_first():
    base, columns = column_bits()
    assert base == 0
    result = {}
    saved = {}
    for shape in shapes():
        height = count = 0
        earliest = SIZE
        for start in map(int, RESIDUES):
            bits = columns[start]
            for x in shape[1:]:
                bits &= columns.get(start + x, 0)
                if not bits:
                    break
            length, best = longest(bits)
            if length < max(2, height):
                continue
            if length > height:
                height, count, earliest = length, 0, SIZE
            count += best.bit_count()
            row = (best & -best).bit_length() - 1
            earliest = min(earliest, start + row * GAP)
        result[shape] = height, count, earliest
        local = []
        for a in range(START-6, START+7-shape[-1]):
            mask = (1 << 13) - 1
            for x in shape:
                row, residue = divmod(a + x, GAP)
                mask &= columns.get(residue, 0) >> row
            local.append(longest(mask)[0])
        saved[shape] = max(local)
    return result, saved


def odd_blocks(low=1, high=SIZE):
    """Separate sieve of all odd numbers, with a 16-row lookahead per block."""
    primes = primes_through(isqrt(high))[1:]
    length = 2_000_000
    for left in range(low | 1, high + 1, 2 * length):
        size = min((high - left) // 2 + 1, length + 16 * GAP // 2 + 6)
        bits = np.ones(size, dtype=np.uint8)
        if left == 1:
            bits[0] = 0
        for p in primes:
            first = max(p*p, left + (-left) % p)
            if first % 2 == 0:
                first += p
            bits[(first - left)//2::p] = 0
        yield left, length, int.from_bytes(np.packbits(bits, bitorder="little"), "little")


def vertical_first(result):
    """For each record, count exact copies and exclude even one extra row."""
    targets = defaultdict(list)
    for shape, (height, count, first) in result.items():
        assert height >= 2 and count and first <= SIZE
        targets[height].append(shape)
    seen = defaultdict(int)
    earliest = {}
    for left, length, bits in odd_blocks():
        heads = (1 << length) - 1
        vertical = bits
        for height in range(2, max(targets) + 1):
            vertical &= vertical >> (GAP // 2)
            if not vertical:
                break
            for shape in targets.get(height, []):
                starts = vertical
                for x in shape[1:]:
                    starts &= vertical >> (x // 2)
                assert not (starts & (starts >> (GAP // 2)) & heads)
                starts &= heads
                if starts:
                    seen[shape] += starts.bit_count()
                    first_bit = (starts & -starts).bit_length() - 1
                    earliest.setdefault(shape, left + 2 * first_bit)
    assert all((seen[shape], earliest[shape]) == record[1:] for shape, record in result.items())


def report(result, saved):
    primes = primes_through(isqrt(SIZE))
    for shape, (height, _, first) in result.items():
        for row in range(height):
            for x in shape:
                n = first + row * GAP + x
                assert 1 < n <= SIZE and gcd(n, GAP) == 1
                assert all(n % p for p in primes if p*p <= n)
    print("Prime columns, shapes, local ceiling, saved height, observed height, ties, first, offsets")
    for width in range(1, 6):
        group = [s for s in result if len(s) == width]
        best = max(result[s][0] for s in group)
        winners = [s for s in group if result[s][0] == best]
        ties = sum(result[s][1] for s in winners)
        first, offsets = min((result[s][2], s) for s in winners)
        local_height = max(saved[s] for s in group)
        print(width, len(group), max(map(ceiling, group)), local_height if local_height >= 2 else "none",
              best, ties, first, offsets)
        if width == 2:
            for s in group:
                print("Gap, local, saved, observed, ties, first", s[-1], ceiling(s), saved[s], *result[s])
    print("Verified shapes", len(result))


def check_gap_eight(result):
    """Certify the complete 17-number interval around each highlighted pair."""
    height, count, start = result[(0, 8)]
    assert (height, count, start) == (7, 1, 13_064_633)
    offsets = [x for x in range(-3, 14) if gcd(start + x, GAP) == 1]
    assert offsets == [0, 8]
    for row in range(height):
        left = start + row * GAP
        for x in range(-3, 14):
            n = left + x
            assert all(n % p for p in range(2, isqrt(n) + 1)) == (x in offsets)
    print("Only prime offsets in each of seven 17-number intervals", offsets)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    records, square = horizontal_first()
    vertical_first(records)
    report(records, square)
    check_gap_eight(records)
