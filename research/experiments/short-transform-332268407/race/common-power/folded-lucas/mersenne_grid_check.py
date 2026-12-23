"""Independent 9 by 9 check, using a sieve instead of the PNG and no grid encoder."""

from collections import Counter
from itertools import combinations
from math import isqrt
from pathlib import Path
from runpy import run_path
from time import process_time

from flint import fmpz
import numpy as np

from principal_mersenne_archives import FIRST, STOP, archive_hits, previous

W = 32_767
N = (W*W+1)//2
R = 4
START = FIRST-R*(W+1)
END = STOP+R*(W+1)
POINTS = [(x, y) for x in range(-R, R+1) for y in range(-R, R+1)
          if (x+y) % 2 == 0 and (x or y)]


def sieve():
    flags = np.ones((END-START)//2+1, dtype=bool)
    for q in range(3, isqrt(END)+1, 2):
        if fmpz(q).is_prime():
            flags[-START*pow(2, -1, q) % q::q] = False
    return flags


def patch(p):
    origin = (N-p) % W
    points = frozenset((x, y) for x, y in POINTS if 0 <= origin+x < W
                       and fmpz(p-y*W-x).is_prime())
    return p % 6, points


def exact_matches(flags, population, features):
    # Intersect required bright positions first, then reject extra primes.
    color, points = features
    selected = population
    for x, y in sorted(points):
        selected = selected[flags[selected - (x+y*W)//2]]
    p = START+2*selected
    p = p[p % 6 == color]
    return [int(v) for v in p if patch(int(v)) == features]


def main():
    started = process_time()
    history = Path(__file__).resolve().parents[2]/"ll-prefix/screen.py"
    later = run_path(str(history))["sets"]()["new_primes"]
    labels = Counter(map(patch, later))
    assert len(labels) == 14
    flags = sieve()
    margin = R*(W+1)//2
    population = np.flatnonzero(flags[margin:-margin]).astype(np.int32)+margin
    assert len(population) == 8_287_943
    omitted = set(previous()) | set(archive_hits())
    costs = []
    for example in later:
        possible = exact_matches(flags, population, patch(example))
        # This direct check omits the earlier sparse-word exclusions. It
        # therefore counts a superset until matched against the PNG replay.
        surviving = [p for p in possible if p not in omitted and
                     all(pow(2, p, 2*k*p+1) != 1 for k in range(1, 17))]
        costs.append(len(surviving))
        print(example, len(possible), len(surviving), surviving if len(surviving) <= 5 else "")
    print("direct group costs", sorted(costs))
    least = min(map(sum, combinations(costs, 7)))
    assert (least, sum(costs)) == (75, 986)
    print("minimum, total by direct enumeration", least, sum(costs))
    print("CPU seconds", round(process_time()-started, 3))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    main()
