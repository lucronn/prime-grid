"""Check six-prime substitutions from quadratic discriminants in the 596 windows."""

from collections import Counter
from csv import DictReader
from fractions import Fraction
from itertools import product
from math import isqrt, prod
from pathlib import Path

import numpy as np
from gmpy2 import is_prime


UNIT = 2_310
END = 536_838_145
SHAPES = [(a, b, a+b) for a in range(1, 3) for b in range(a+1, 7-a)]


def windows():
    with Path(__file__).with_name("prime_thirteen.csv").open(newline="") as source:
        for row in DictReader(source):
            n, start, step, last = map(int, row.values())
            run = tuple(start + j*step for j in range(n))
            assert step % 30_030 == 0 and run[-1] == last <= END
            assert start > 11 and all(map(is_prime, run))
            for i in range(n-12):
                yield run[i:i+13], step, run


def check_moduli():
    # Q is divisible by p² at every p | 2310. Check the allowed lifts
    # directly, including the ramified case p=3 and the split case p=7.
    for p in (2, 3, 5, 7, 11):
        nonzero = {(u % p, v % p) for u, v in product(range(p*p), repeat=2)
                   if (u*u + u*v + v*v) % (p*p) == 0 and (u % p or v % p)}
        if p == 7:
            assert len(nonzero) == 12
            for u, v in nonzero:
                offsets = (u, v, u+v, -u, -v, -u-v)
                assert {t % p for t in offsets} == set(range(1, p))
        else:
            assert not nonzero


def solve(step, shape):
    """Enumerate u by (2v+u)² = 4Q−3u² and v>u, in units of 2310."""
    a, b, _ = shape
    target = (a*a + a*b + b*b) * (step // UNIT)**2
    assert 4*target < 2**52
    limit = isqrt((target - 1) // 3)
    x = np.arange(1, limit + 1, dtype=np.int64)
    discriminant = 4*target - 3*x*x
    roots = np.rint(np.sqrt(discriminant)).astype(np.int64)
    error = discriminant - roots*roots
    # The adjacent positive squares are farther from r² than r. This
    # integer check prevents float rounding from hiding a square.
    assert np.all(roots > 1) and np.all(np.abs(error) <= roots)
    solutions = []
    for index in np.flatnonzero(error == 0):
        u = int(x[index])
        v, remainder = divmod(int(roots[index]) - u, 2)
        assert remainder == 0 and 0 < u < v and u*u + u*v + v*v == target
        solutions.append((UNIT*u, UNIT*v, UNIT*(u+v)))
    old = tuple(step*z for z in shape)
    solutions.remove(old)
    return limit, solutions


def opposite(pivot, distances):
    return {pivot + sign*d for d in distances for sign in (-1, 1)}


def verify(run, old, new, delta):
    assert old <= set(run) and not new.intersection(run)
    altered = (set(run) - old) | new
    assert len(altered) == len(run)
    for n in new:
        assert n >= 2 and all(n % d for d in range(2, isqrt(n)+1))
    changes = [sum(x**k for x in altered) - sum(x**k for x in run) for k in range(1, 7)]
    assert changes == [0]*5 + [delta] and delta != 0


def main():
    check_moduli()
    lines = list(windows())
    steps = sorted({step for _, step, _ in lines})
    assert len(lines) == 596 and len(steps) == 393 and len(SHAPES) == 6
    tables = {}
    attempts = 0
    for step, shape in product(steps, SHAPES):
        count, options = solve(step, shape)
        tables[step, shape] = options
        attempts += count
    print("u tested, representations including originals",
          attempts, sum(1 + len(opts) for opts in tables.values()))

    histogram = Counter()
    distinct = set()
    hits = []
    spans = Counter()
    outside = Counter()
    placements = 0
    for line, step, run in lines:
        for index, pivot in enumerate(line):
            for shape in SHAPES:
                if shape[-1] > min(index, 12-index):
                    continue
                placements += 1
                source = tuple(z*step for z in shape)
                q = sum(t*t for t in source) // 2
                # A prime set avoiding division by 7 by including 7 itself
                # would require P ≡ 7 mod 330 and P−7 ≤ u+v ≤ sqrt(4Q/3).
                assert (pivot-7) % 330 or 3*(pivot-7)**2 > 4*q
                for triple in tables[step, shape]:
                    new = opposite(pivot, triple)
                    assert len(new) == 6 and new.isdisjoint(line)
                    distinct.add((pivot, triple))
                    outside["below"] += min(new) < 2
                    outside["above"] += max(new) > END
                    count = sum(n >= 2 and is_prime(n) for n in new)
                    histogram[count] += 1
                    if count != 6:
                        continue
                    old = opposite(pivot, source)
                    sixth = 6*(prod(triple)**2 - prod(source)**2)
                    verify(line, old, new, sixth)
                    if len(run) > 13:
                        verify(run, old, new, sixth)
                    assert 1 <= min(new) and max(new) <= END
                    spans[len(run)] += 1
                    radius = max(abs(x-y) for x, y in zip(source, triple, strict=True))
                    hits.append((line[0], step, index+1, source, triple, tuple(sorted(new)), radius))

    print("Window placements, fresh candidates, distinct additions, outside",
          placements, histogram.total(), len(distinct), dict(outside))
    print("Number prime in new six", sorted(histogram.items()))
    print("Matches, windows, distinct additions, run lengths",
          len(hits), len({h[:2] for h in hits}), len({h[5] for h in hits}), sorted(spans.items()))
    print("Smallest radius and fraction of row", min(h[-1] for h in hits),
          min(Fraction(h[-1], h[1]) for h in hits))
    for hit in sorted(hits):
        print("Start, step, pivot row, old and new distances, added primes, radius", *hit)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all checks")
    main()
