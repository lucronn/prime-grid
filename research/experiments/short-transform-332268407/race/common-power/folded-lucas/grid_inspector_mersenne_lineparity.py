"""Disjoint odd-slope directions and signed progressions for the Mersenne sweep."""

import resource
from collections import Counter
from math import gcd, isqrt
from time import process_time

from grid_inspector_mersenne_lines import ll, merged_line, odd_root, reference
from grid_inspector_mersenne_lines import stream as original


def keep_top(u, v, bound):
    """Remove a full-depth class if covered below or assigned to its partner."""
    if u + v <= bound:
        # Equality gives the bottom direction (1, 1) scaled by bound.
        return u + v < bound
    # Largest a below bound with v*a = bound^2 mod u minimizes b.
    residue = bound * bound * pow(v, -1, u) % u
    a = bound - 1 - (bound - 1 - residue) % u
    b = (bound * bound - v * a) // u
    if b >= bound:
        return True
    if a % 2 == 0:
        return False
    return (max(u, v), min(u, v)) < (max(a, b), min(a, b))


def directions(m, stats):
    bound = 1 << m
    for u in range(1, bound, 2):
        for v in range(1, bound, 2):
            if gcd(u, v) > 1:
                continue
            stats["raw"] += 1
            level = (max(u, v) - 1).bit_length()
            if level == m and not keep_top(u, v, bound):
                continue
            stats["chosen"] += 1
            yield u, v, level


def constants(norm, s, first, last):
    """Emit the surviving positive C directly from disjoint signed residue classes."""
    period = 1 << (2 * s)
    limit = isqrt((norm << last) - 1)
    # Stop splitting once the high branch has order-one length.
    depth = min((first - 2 * s - 3) // 2, (limit // period).bit_length() // 2)
    depth = max(depth, 0)
    bits = 2 * s + (2 * depth + 2 if depth else 1)
    root = odd_root(-norm, bits)
    left = -((limit + root) // period)
    right = (limit - root) // period
    for j in range(depth):
        power = 1 << (2 * j)
        step = 8 * power
        start = left + (5 * root * power - left) % step
        for k in range(start, right + 1, step):
            yield abs(root + k * period)
    step = 1 << (2 * depth)
    for k in range(left + (-left) % step, right + 1, step):
        yield abs(root + k * period)


def stream(first, last, stats):
    m = (last + 5) // 6
    assert m >= 2 and 4 * m + 1 <= first <= last and first % 2 == last % 2 == 1
    for u, v, level in directions(m, stats):
        norm = u * u + 6 * v * v
        for c in constants(norm, m + level, first, last):
            stats["constants"] += 1
            offset = (c * c + norm) // 2
            for p, w in merged_line(u, v, norm, c, offset, first, last, stats):
                for signed_w in (w, -w) if w else (0,):
                    x, r = divmod(u * c - 6 * v * signed_w, norm)
                    y, t = divmod(v * c + u * signed_w, norm)
                    if not r and not t:
                        yield p, abs(x), abs(y)


def verify_cover(m):
    bound = 1 << m
    size = bound * bound
    stats = Counter()
    retained = set(directions(m, stats))
    marks = bytearray(size // 4)
    lower = Counter()
    for u, v, level in retained:
        assert (v, u, level) in retained
        if level < m:
            lower[level] += 1
        step = 1 << (m + level)
        slope = v * pow(u, -1, step) % step
        for residue in range(slope, size, step):
            marks[min(residue, size - residue) // 2] += 1
    assert min(marks) == max(marks) == 1
    top = size // 4 - sum(n << (m - level) for level, n in lower.items())
    assert len(retained) == top + sum(lower.values())
    assert top >= size // 16 - bound // 4
    assert len(retained) % 2 == 1
    print(
        "Bits, raw, retained, top, slopes",
        m,
        stats["raw"],
        len(retained),
        top,
        len(marks),
    )


def check_blocks():
    depth = 3
    width = 2 * 4**depth
    count = 0
    for m in range(2, 6):
        for u, v, level in directions(m, Counter()):
            s = m + level
            period = 4**s
            norm = u * u + 6 * v * v
            root = odd_root(-norm, 2 * s + 2 * depth + 2)
            survivors = 0
            for k in range(-width // 2, width // 2):
                value = ((root + period * k) ** 2 + norm) // (2 * period)
                valuation = (value & -value).bit_length() - 1
                exact = valuation >= 2 * depth or (
                    valuation % 2 == 0 and (value >> valuation) % 8 == 5
                )
                mask = k % 4**depth == 0 or any(
                    (k - 5 * root * 4**j) % (8 * 4**j) == 0 for j in range(depth)
                )
                assert mask == exact
                survivors += mask
            assert survivors == (4**depth + 5) // 3
            count += 1
    print("Blocks, shifts per block, remaining per block", count, width, survivors)


def check_sweep(first, last):
    stats = Counter()
    start = process_time()
    recovered = list(stream(first, last, stats))
    elapsed = process_time() - start
    old = Counter()
    start = process_time()
    baseline = list(original(first, last, old))
    baseline_elapsed = process_time() - start
    assert sorted(baseline) == sorted(recovered)
    assert len(recovered) == len(set(recovered))
    assert set(recovered) == reference(first, last)
    parity = Counter()
    for p, x, y in recovered:
        parity[p] ^= gcd(x, y) == 1
    assert all(parity[p] == ll(p) for p in range(first, last + 1, 2))
    print(
        "Interval, original and retained lines, points, original and retained CPU s",
        first,
        last,
        old["lines"],
        stats["constants"],
        len(recovered),
        round(baseline_elapsed, 6),
        round(elapsed, 6),
    )


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (2, 3))
    start = process_time()
    for m in range(2, 9):
        verify_cover(m)
    check_blocks()
    for m in range(2, 9):
        check_sweep(4 * m + 1, 6 * m - 1)
    check_sweep(37, 47)
    print("CPU seconds", process_time() - start)
