"""Search for the first cubic match without a common half-turn."""

from bisect import bisect_right
from collections import Counter, defaultdict
from itertools import accumulate
from math import isqrt

from prime_thirteen_queens import FIRST, STEP, half_turn, ordered, paths, rectangles, row_pairs
from prime_thirteen_queens_radius import board
from prime_thirteen_queens_sums import degree, prime_paths, recover
from prime_thirteen_spacing import ORTHANT, equations, impose, pivots
from prime_thirteen_simultaneous import common_widths

BOUND = 177_906
SQUARE = (5, -3, 1, -4, 4, -5, 0, 2, 6, -2, -6, -1, 3)


def match(path, pools):
    """Eliminate h6, join the remaining two and three terms, then recover h6."""
    rows = [(path.index(j)-6, path.index(-j)-6) for j in range(1, 7)]
    weights = [a-b for a, b in rows]
    # The two coefficients for each width are a-b and (a-b)(a+b).
    # Subtract (a6+b6) times the first equation from the second.
    x, y, z, u, v, zero = [w*(i+j-sum(rows[-1])) for w, (i, j) in zip(weights, rows)]
    assert zero == 0
    first, second, third, fourth, fifth, sixth = pools
    left = defaultdict(list)
    allowed = set(sixth)
    for b in second:
        for a in first:
            if a >= b:
                break
            left[x*a+y*b].append((a, b))
    for d in fourth:
        for c in third:
            if c >= d:
                break
            base = -z*c-u*d
            for e in reversed(fifth):
                if e <= d:
                    break
                for a, b in left.get(base-v*e, ()):
                    if b >= c:
                        continue
                    lower = (a, b, c, d, e)
                    f, rem = divmod(-sum(w*h for w, h in zip(weights, lower)), weights[-1])
                    if not rem and f > e and f in allowed:
                        yield lower + (f,)


def verify(item):
    widths, path = item
    a, b, line = prime_paths(FIRST, STEP, path, widths)
    center = line[6]
    cells = board(line, widths)
    primes = {p for p in cells if all(p % d for d in range(2, isqrt(p)+1))}
    outer = set(a+b)-{center}
    assert len(cells) == 169 and len(outer) == 24
    assert outer.isdisjoint(line) and set(a+b+line) <= primes
    assert degree(a, b, 4) == 3
    assert not any(2*center-p in outer for p in outer)
    counts = [recover(outer, k) for k in range(1, 4)]
    print("Widths, path, pivot, primes, partitions", widths, path, pivots(path), len(primes), counts)
    print("Power sums", [sum(x**k for x in a) for k in range(1, 4)])
    print("Fourth-power gap", sum(x**4-y**4 for x, y in zip(a, b)))
    print("Centered cubic sum", sum((x-center)**3 for x in a))
    return len(primes), counts


def uniform_cap():
    """Integer witnesses for every feasible path, allowing the row step to vary."""
    witnesses = {}
    for path in paths():
        rays = impose(ORTHANT, equations(path))
        if not rays:
            continue
        # Each coordinate occurs in at least one ray. Their sum is strictly positive.
        widths = tuple(accumulate(map(sum, zip(*rays))))
        if widths[-1] > 591:
            widths = next(match(path, [range(1, 51)]*6))
        assert 0 < widths[0] and all(x < y for x, y in zip(widths, widths[1:]))
        a, b, _ = prime_paths(FIRST, STEP, path, widths)
        assert degree(a, b, 3) == 3
        witnesses[path] = widths
    assert len(witnesses) == 52 and max(w[-1] for w in witnesses.values()) == 591
    opposite = tuple(-j for j in reversed(SQUARE))
    assert {p for p, w in witnesses.items() if w[-1] == 591} == {SQUARE, opposite}
    assert witnesses[SQUARE] == witnesses[opposite] == (1, 2, 172, 173, 174, 591)
    print("Paths covered, cap, row step, progression length", len(witnesses), 591, 1183, 13*1183)


def same_ranks(options):
    """Solve the equations for the original square match or its reversal.

    The gaps d-c and e-d are small compared with c. In these coordinates
    c = 45a + 4b + 54(d-c) + 65(e-d), f = 153a + 13b + 187(d-c) + 225(e-d).
    """
    first, second, third, fourth, fifth, sixth = options
    maximum = sixth[-1]
    allowed = set(sixth)
    left = defaultdict(list)
    for a in first:
        if 166*a >= maximum:
            break
        for b in second:
            if 153*a+13*b >= maximum:
                break
            if a < b:
                left[45*a+4*b].append((a, b))
    for c in third:
        if 13*c > 4*maximum:
            break
        for i in range(bisect_right(fourth, c), len(fourth)):
            d = fourth[i]
            rest = c-54*(d-c)
            if rest <= 0:
                break
            for j in range(bisect_right(fifth, d), len(fifth)):
                e = fifth[j]
                target = rest-65*(e-d)
                if target <= 0:
                    break
                for a, b in left.get(target, ()):
                    f = 153*a+13*b+187*(d-c)+225*(e-d)
                    if b < c and f in allowed:
                        yield a, b, c, d, e, f


def extend_square():
    pool = common_widths()
    for path, radius in [(SQUARE, 4_259_730), (tuple(-j for j in reversed(SQUARE)), 6_868_926)]:
        results = sorted(same_ranks([pool(rows) for rows in rectangles(path)]), key=lambda w: w[-1])
        assert len(results) == 24 and results[0][-1] == radius < results[1][-1]
        counts = Counter()
        for widths in results:
            a, b, line = prime_paths(FIRST, STEP, path, widths)
            assert degree(a, b, 4) == 3
            counts[len(set(a+b+line)), len(board(line, widths)) == 169] += 1
        assert counts == {(37, True): 22, (33, False): 2}
        print("Changing widths only, distinct prime counts and full boards", counts)
        print("Widths, prime count and partitions", results[0], verify((results[0], path)))


def main():
    sides = row_pairs(FIRST, STEP, BOUND)
    pools = {(i, j): sorted(sides[i] & sides[j]) for i in sides for j in sides if i < j}
    population = Counter()
    found = []
    for path in paths():
        if half_turn(path):
            continue
        possible = bool(impose(ORTHANT, equations(path)))
        options = [pools[pair] for pair in rectangles(path)]
        population[possible] += sum(n for h, n in ordered(options))
        if possible:
            found.extend((w, path) for w in match(path, options))
    found.sort(key=lambda row: row[0][-1])
    print("Asymmetric pairs before moment tests by feasible geometry", population)
    assert [w[-1] for w, _ in found] == [125_880, 169_644, 177_906]
    assert list(map(verify, found)) == [(77, [280, 1, 1]), (79, [378, 1, 1]), (68, [385, 1, 1])]
    uniform_cap()
    extend_square()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    main()
