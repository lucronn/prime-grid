"""Replay the fixed (+4, -1) shift using diagonal coordinates and a fresh interval."""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from math import isqrt
from time import process_time

import numpy as np
from flint import ctx

from grid_companion_powers import viewer_sieve
from grid_eisenstein_150m import remainders
from grid_eisenstein_slice import prime_range
from grid_order_new_theta36_annulus import MID, STEP, permutation
from grid_order_new_theta36_chunkextend import (
    END, EXPECTED, EXPONENT, LIMIT, build_wheel, verify,
)

STOP = 166_000_000
SHIFT = (4, -1)
ALL_RECORDS = "3e3e056f517231c2d5e8d1ec50f88b158039b66066dddb23e8978132b4068cd0"


def norm_cells(primes):
    """Enumerate s = a+c and t = a-c, so 4p = 3s²+t² with 0 < t < s."""
    indices = np.full(STOP - LIMIT, -1, dtype=np.int32)
    indices[primes - LIMIT - 1] = np.arange(len(primes))
    a, c = np.zeros((2, len(primes)), dtype=np.int64)
    for s in range(isqrt(LIMIT) + 1, isqrt(4 * STOP // 3) + 1):
        base = 3 * s * s
        first = isqrt(max(0, 4 * LIMIT - base)) + 1
        first += (first - s) % 2
        last = min(s - 1, isqrt(4 * STOP - base))
        t = np.arange(first, last + 1, 2)
        ids = indices[(base + t * t) // 4 - LIMIT - 1]
        valid = ids >= 0
        a[ids[valid]] = (s + t[valid]) // 2
        c[ids[valid]] = (s - t[valid]) // 2
    assert np.all((a > c) & (c > 0) & (a*a + a*c + c*c == primes))
    return a, c


def read_grid():
    last = STOP - (STOP - 1) % 6
    size = (last - LIMIT + 5) // 6
    pixels = viewer_sieve(STOP, f"process.stdout.write(primeProgression({last},{size},6).reverse());")
    assert len(pixels) == size
    primes = LIMIT + 1 + 6 * np.flatnonzero(np.frombuffer(pixels, dtype=np.uint8))
    assert primes.tolist() == [p for p in prime_range(LIMIT + 1, STOP) if p % 6 == 1]
    a, c = norm_cells(primes)
    wheel, common, count = build_wheel()
    residuals = remainders(primes.astype(np.uint32), wheel)
    # Recover b from the point itself. The other orientation gives -b modulo p.
    roots = []
    for p, x, y, r in zip(primes.tolist(), a.tolist(), c.tolist(), residuals.tolist(), strict=True):
        scale = 6 * y * r * pow(3, EXPONENT, p)
        roots.append(-(2*x + y) * pow(scale, -1, p) % p)
    b = np.array(roots)
    flip = b % 2 == 0
    b[flip] = primes[flip] - b[flip]
    a[flip], c[flip] = c[flip], a[flip]
    hit = np.array([v <= LIMIT and common % v == 0 for v in b.tolist()])
    pairs = np.column_stack((primes[hit], b[hit])).astype("<u4")
    old = pairs[pairs[:, 0] <= END]
    assert sha256(old.tobytes()).hexdigest() == EXPECTED
    verify(wheel, primes.tolist(), b.tolist(), list(zip(primes[hit].tolist(), b[hit].tolist())))
    digest = sha256(pairs.tobytes()).hexdigest()
    assert digest == ALL_RECORDS
    print("All strike records through", STOP, digest)
    return primes, a, c, b, hit, count


def compare(p, a, c, hit, start):
    """Use ordered pairs of grid points with both endpoints in this interval."""
    points = {(x, y): i for i, (x, y) in enumerate(zip(a.tolist(), c.tolist()))}
    assert len(points) == len(p)
    dx, dy = SHIFT
    edges = []
    for (x, y), i in points.items():
        j = points.get((x + dx, y + dy))
        if j is not None:
            edges.append((i, j))
    left, right = np.array(edges).T
    bands = (p - start - 1) // STEP
    size = np.bincount(bands)
    marks = np.bincount(bands[hit], minlength=len(size))
    counts = Counter(zip(bands[left].tolist(), bands[right].tolist()))
    mean = Fraction()
    for (i, j), n in counts.items():
        same = int(i == j)
        mean += n * Fraction(int(marks[i]), int(size[i])) * Fraction(
            int(marks[j]) - same, int(size[j]) - same
        )
    matches = int(np.count_nonzero(hit[left] & hit[right]))
    print("Start, cells, strikes, pairs, matches, expectation, ratio",
          start, len(p), int(hit.sum()), len(edges), matches, float(mean), float(matches / mean))
    observed = (matches - float(mean), dx, dy, len(edges), matches, float(mean))
    return observed, left, right, size, marks


def run():
    p, a, c, b, hit, count = read_grid()
    seen = set()
    comparisons = []
    for start, stop in ((LIMIT, MID), (MID, END), (END, STOP)):
        section = slice(*np.searchsorted(p, [start, stop], side="right"))
        result = compare(p[section], a[section], c[section], hit[section], start)
        comparisons.append(result[0])
        struck = set(b[section][hit[section]].tolist())
        print("Distinct b, previously struck, new", len(struck), len(seen & struck), len(struck - seen))
        seen.update(struck)
        if start == LIMIT:
            assert result[0][3:5] == (3139, 84)
        elif start == MID:
            assert result[0][3:5] == (3060, 56) and len(seen) == 30_313
        else:
            assert result[0][3:5] == (5907, 109) and len(seen) == 58_500
    shuffled = permutation(result)
    assert np.count_nonzero(shuffled >= result[0][4]) == 388
    held_matches = sum(row[4] for row in comparisons[1:])
    held_mean = sum(row[5] for row in comparisons[1:])
    print("Two held-out intervals, matches, expectation, ratio",
          held_matches, held_mean, held_matches / held_mean)
    print("Total exclusions and unresolved", len(seen), count - len(seen))
    return p, b, a, c, hit, comparisons, shuffled


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    begin = process_time()
    run()
    print("CPU seconds", round(process_time() - begin, 3))
