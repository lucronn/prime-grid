"""Represent all thirteen original primes as pairwise averages of new primes."""

from collections import Counter
from itertools import combinations

from flint import fmpz

from prime_thirteen_directions import FIRST, ROWS, STEP, windows
from prime_thirteen_reflect import trial
from prime_thirteen_slopes_check import strip_widths

SHAPES = ((2, 7), (3, 5), (4, 4))
TARGET = frozenset(ROWS)


def subsets(available, count):
    for extra in combinations(available, count-1):
        yield tuple(sorted((0, *extra)))


def rectangles(a, d, h, limit, shapes=SHAPES):
    """The smallest midpoint uses a−h and a+h. Use them as index zero."""
    def others(offset):
        low = -((limit+offset)//(2*d))
        high = (12*d+limit-offset)//(2*d)
        for k in range(low, high+1):
            shift = offset+2*d*k
            if k == 0 or shift % d == 0 and 0 <= shift <= 12*d:
                continue
            if h % d == 0 and shift*offset < 0:
                continue
            if fmpz(a+shift).is_prime():
                yield k

    left, right = tuple(others(-h)), tuple(others(h))
    for m, n in shapes:
        for r, s in sorted({(m, n), (n, m)}):
            if len(left) < r-1 or len(right) < s-1:
                continue
            for x in subsets(left, r):
                for y in subsets(right, s):
                    sums = {i+j for i in x for j in y}
                    if TARGET <= sums:
                        u = tuple(a-h+2*d*i for i in x)
                        v = tuple(a+h+2*d*j for j in y)
                        radius = max(a-min(u+v), max(u+v)-(a+12*d))
                        yield (m, n), sums == TARGET, radius, u, v


def verify(a, d, m, n, exact, u, v):
    centers = {a+i*d for i in ROWS}
    assert len(set(u+v) | centers) == 13+m+n
    assert all(map(trial, u+v)) and all(map(trial, centers))
    averages = Counter((p+q)//2 for p in u for q in v)
    assert centers <= averages.keys() and (centers == averages.keys()) == exact
    return tuple(averages[a+i*d] for i in ROWS)


def check_panel():
    results = Counter()
    lines = {shape: set() for shape in SHAPES}
    best = {}
    for a, d in windows():
        for h in strip_widths(a, d):
            for shape, exact, radius, u, v in rectangles(a, d, h, 15014):
                assert exact and radius == h
                verify(a, d, *shape, exact, u, v)
                key = (h, a, d, u, v)
                results[shape] += 1
                lines[shape].add((a, d))
                best[shape] = min(best.get(shape, key), key)
    print("Panel", results, best)
    print("Windows per shape", {shape: len(group) for shape, group in lines.items()})
    assert results == {(4, 4): 66, (2, 7): 2}


def saved(limit, shapes=SHAPES):
    winners = {}
    tested = 0
    for h in range(6, limit+1, 6):
        if fmpz(FIRST-h).is_prime() and fmpz(FIRST+h).is_prime():
            tested += 1
            for shape, exact, radius, u, v in rectangles(FIRST, STEP, h, limit, shapes):
                for criterion in (False, True) if exact else (False,):
                    key = shape, criterion
                    if key not in winners or radius < winners[key][0]:
                        winners[key] = radius, set()
                    if radius == winners[key][0]:
                        winners[key][1].add((u, v))
    print("Limit, first pairs", limit, tested)
    for (shape, criterion), (radius, entries) in sorted(winners.items()):
        for u, v in entries:
            exact = all(FIRST <= (p+q)//2 <= FIRST+12*STEP for p in u for q in v)
            verify(FIRST, STEP, *shape, exact, u, v)
            assert exact or not criterion
        print(shape, criterion, radius, len(entries), sorted(entries))
    return winners


def layouts():
    for m, n in SHAPES:
        shapes = []
        for x in combinations(range(1, 13), m-1):
            bound = 12-x[-1]
            if bound < n-1:
                continue
            for y in combinations(range(1, bound), n-2):
                u, v = (0, *x), (0, *y, bound)
                if {i+j for i in u for j in v} == TARGET:
                    shapes.append((u, v))
        print("Ordered full layouts", m, n, len(shapes),
              "span counts", sorted(Counter(x[-1] for x, y in shapes).items()))
        for side in zip(*shapes):
            print("Forced indices", sorted(set.intersection(*map(set, side))))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    layouts()
    check_panel()
    best = saved(121_944, ((3, 5), (4, 4)))
    best.update(saved(182_466, ((2, 7),)))
    assert {(shape, full): (r, len(pairs)) for (shape, full), (r, pairs) in best.items()} == {
        ((2, 7), False): (182466, 1), ((2, 7), True): (182466, 1),
        ((3, 5), False): (116364, 1), ((3, 5), True): (121944, 2),
        ((4, 4), False): (35640, 1), ((4, 4), True): (35640, 1),
    }
    (u, v), = best[(4, 4), True][1]
    assert verify(FIRST, STEP, 4, 4, True, u, v) == (1,1,1,2,1,1,2,1,1,2,1,1,1)
    for group in (u, v):
        assert group[0]+group[3] == group[1]+group[2]
