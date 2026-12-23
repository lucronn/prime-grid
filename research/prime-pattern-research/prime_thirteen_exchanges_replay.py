"""Replay the rational lifts, independent prime-position join and norm family."""

from collections import Counter
from math import gcd
from pathlib import Path
from sys import argv

from prime_thirteen_directions import windows
from prime_thirteen_exchanges_four import (DENOMINATORS, exchanges, fifth_change, instantiate,
                                           pair_exchanges, placements, valid)
from prime_thirteen_exchanges_grid import split_profiles
from prime_thirteen_moments import prime
from prime_thirteen_norm import distances, norm, triples
from structure import primes_through


def records(file, prefix):
    rows = []
    for line in Path(file).read_text().splitlines():
        values = [int(v) for v in line.split()]
        assert len(values) == prefix+13
        rows.append((*values[:prefix+1], tuple(values[-12:-6]), tuple(values[-6:])))
    assert len(set(rows)) == len(rows)
    return set(rows)


def reflected(p):
    for original in triples(p):
        edge = original[-1]//p
        for new in distances(norm(*original[:2])):
            if new == original or gcd(p, *new) > 1:
                continue
            for pivot in range(edge, 13-edge):
                removed = tuple(sorted(pivot+s*(x//p) for x in original for s in (-1, 1)))
                inserted = tuple(sorted(pivot*p+s*x for x in new for s in (-1, 1)))
                yield p, removed, inserted


def main(lifts, grid):
    shapes = records(lifts, 0)
    small = {row for p in DENOMINATORS for row in exchanges(p)}
    assert small == {s for s in shapes if s[0] <= 43}
    primes = primes_through(1489)
    assert all(s[0] in primes and valid(s) for s in shapes)
    assert sum(len(split_profiles(p)) for p in primes) == 211_975
    four = {s for s in shapes if fifth_change(s)}
    assert four == set(placements()) == set(pair_exchanges())
    assert shapes-four == {s for p in primes for s in reflected(p)}
    print("Small, full, through five, through four only", len(small), len(shapes),
          len(shapes-four), len(four))

    frequency = Counter()
    found = set()
    for first, step in windows():
        for shape in shapes:
            if step % shape[0]:
                continue
            _, new = instantiate(first, step, shape)
            count = sum(map(prime, new))
            if shape in four:
                frequency[step % 49 == 0, count] += 1
            if count == 6:
                found.add((first, step, *shape))
    assert found == records(grid, 2)
    assert not any(hit[2:] in four for hit in found)
    print("Prime hits, by denominator", len(found), sorted(Counter(s[2] for s in found).items()))
    print("Four-only distribution", sorted(frequency.items()))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main(*argv[1:])
