"""Complete-row divisor tags and a capped first-hit probability bound."""

from array import array
from collections import Counter
from fractions import Fraction as F
from itertools import product

from quadratic_line_radius_strip_anchored import marker
from quadratic_line_radius_strip_singular_budget import N
from quadratic_line_radius_strip_ternary_line import SQUARE
from structure import primes_through


CUTOFFS = (31, 61, 127, 251, 509, 1021)
PRIMES = primes_through(1100)[1:]
GRID = 10**12
ODD = 26_800_000_000
BAD = 525_000_000
DEBIT = 36_000


def powers(z):
    terms = {}
    for q in PRIMES:
        if q > z:
            break
        d = q
        while d <= z:
            terms[d] = q
            d *= q
    return terms


def unique_divisors(z, maximum):
    # Enumerate possible gcds with the lcm, in increasing prime-factor order.
    primes = [q for q in PRIMES if q <= z]
    limit = next(q for q in PRIMES if q > z)

    def count(d, start, least):
        hits = int(d*least > maximum)
        for j in range(start, len(primes)):
            q = primes[j]
            if d*q > maximum:
                break
            power = q
            while power <= z and d*power <= maximum:
                new_least = min(q, least) if power*q > z else least
                hits += count(d*power, j+1, new_least)
                power *= q
        return hits

    return count(1, 0, limit)


def schedule(uniques, tests):
    success = 13_775_187_000*uniques//N
    neutral = ODD-success-BAD
    assert neutral >= 0
    lower = [0]*65
    best = None
    for rows in range(1, 2049):
        if best and rows+tests > best[0]:
            break
        previous = lower
        lower = [0]*65
        for cap in range(1, 65):
            lower[cap] = success+((GRID-ODD)*previous[cap]+neutral*previous[cap-1])//GRID
            assert previous[cap-1] <= previous[cap] <= lower[cap]
            charged = lower[cap]-rows*DEBIT
            if charged >= GRID//2:
                choice = (rows+cap*tests, rows, cap, charged)
                if best is None or choice < best:
                    best = choice
    return best


def exact_counts():
    tags = array("I", [1])*N
    result = []
    old = 1
    for z in CUTOFFS:
        queries = powers(z)
        for d, q in queries.items():
            if d > old:
                for i in range(d//2, N, d):
                    tags[i] *= q
        old = z
        counts = array("I", [0])*(2*N)
        for tag in tags:
            counts[tag] += 1
        unique = counts.count(1)
        assert unique == unique_divisors(z, 2*N-1)
        assert all(counts[tag] != 1 or tag == 2*i+1 for i, tag in enumerate(tags))
        best = schedule(unique, len(queries))
        width = (2*N-1+max(queries))//(2*max(queries))
        print("Cutoff, tests, minimum width, unique, plan", z, len(queries), width, unique, best)
        if best is not None:
            result.append((*best, z))
    visits, rows, cap, win, z = min(result)
    print("Selected", z, visits, rows, cap, win/GRID)
    cost = rows*N+cap*sum((2*N-1+d)//(2*d) for d in powers(z))
    print("Primary positions, total visits with masks, random bytes",
          rows*N, cost, rows*222_000_128//8)
    for ratio in (1, F(3, 2), 2):
        primary = (2*221_461_886+69_863_447-1+ratio*69_863_446)*SQUARE
        other = min(2*332_192_828, 291_325_334+ratio*291_325_331)*SQUARE
        print("Seconds per visit", ratio, (290*86400-primary-other-F(cost, 1000))//visits)


def controls():
    stats = Counter()
    failure = None
    for n in (4, 8, 16):
        for z in (3, 5, 7, 11):
            queries = powers(z)
            classes = {}
            for i in range(n):
                code = tuple((2*i+1) % d == 0 for d in queries)
                classes.setdefault(code, []).append(i)
            assert sum(len(v) == 1 for v in classes.values()) == unique_divisors(z, 2*n-1)
            if n <= 8:
                for bits in product((0, 1), repeat=n):
                    if sum(bits) % 2 == 0:
                        continue
                    code = tuple(sum(bits[d//2::d]) % 2 for d in queries)
                    group = classes.get(code, [])
                    if len(group) == 1:
                        stats["accepted"] += 1
                        if not bits[group[0]]:
                            assert sum(bits) >= 3
                            stats["misses"] += 1
                            if failure is None:
                                failure = n, z, bits, group
                    if sum(bits) == 1:
                        assert bits.index(1) in group
                        stats["singletons"] += 1
                    stats["odd masks"] += 1
            for H in (3, 7, 9, 21):
                B = 3*H*H
                A = B*(2*n-1)**2+13
                row = [marker(A-B*t*t) for t in range(1, 2*n, 2)]
                for d in queries:
                    recomputed = []
                    t = 1
                    while A > B*d*d*t*t:
                        recomputed.append(marker(A-B*d*d*t*t))
                        t += 2
                    assert recomputed == row[d//2::d]
                    stats["dilations"] += 1
    assert failure
    print("Tiny controls", dict(stats), "false tag", failure)


if __name__ == "__main__":
    controls()
    exact_counts()
