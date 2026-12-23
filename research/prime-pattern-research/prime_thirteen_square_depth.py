from collections import Counter
from math import gcd
from pathlib import Path
from sys import argv

from gmpy2 import is_prime

from prime_thirteen_slopes_check import ordinary_sieve
from prime_thirteen_square_seeds import CELLS, LOW, HIGH


def reachable(x, y, flags):
    """Enumerate the first thirteen rounds. Reflect each target to test round 14."""
    known = [3, x, y]
    start = 0
    for depth in range(1, 14):
        stop = len(known)
        fresh = set()
        for i in range(start, stop):
            a = known[i]
            for b in known[:i]:
                s = a+b
                if s % 4 == 2 and flags[s//4]:
                    fresh.add(s//2)
        fresh.difference_update(known)
        if not fresh:
            assert not set(CELLS).issubset(known)
            return depth, len(known), None
        known.extend(fresh)
        start = stop
    pool = set(known)
    reached = [m for m in CELLS if any(2*m-p in pool for p in known)]
    return 14, len(known), reached


def exhaust(path):
    flags = ordinary_sieve(HIGH+LOW-3)
    rows = [tuple(map(int, line.split())) for line in path.read_text().splitlines()]
    assert len(rows) == len(set(rows)) == 16466
    stops, coverage = Counter(), Counter()
    peak = 0
    for d, x, y in rows:
        assert x % 3 == 1 and y % 3 == 2
        assert HIGH < min(x, y) and max(x, y) <= HIGH+LOW-3
        assert gcd(x-3, y-3) == 2*d and 16384 % d == 0
        assert is_prime(x) and is_prime(y)
        depth, count, reached = reachable(x, y, flags)
        stops[depth] += 1
        if reached is not None:
            peak = max(peak, count)
            coverage[len(reached)] += 1
            if reached:
                print(d, x, y, count, len(reached), reached)
    print("First stalled round, 14 if active after 13", sorted(stops.items()))
    print("Coverage among active starts, peak through 13", sorted(coverage.items()), peak)
    assert 35 not in coverage


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    exhaust(Path(argv[1]))
