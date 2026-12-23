"""Finite rank, Walsh, norm and visit controls for translated replies."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import comb, factorial, prod

from prime_cache import (
    DEGREE, DENSITY_LOW, EPS, INFLATE, N, deficit_price, rank_tails, setup,
)
from prime_cube_compact import addresses, pairs, triangular
from prime_project_arms import rank


def rank_check():
    cases = weighted = inequalities = 0
    for n, copies in ((4, 1), (4, 2), (4, 3), (8, 1), (8, 2)):
        for fixed in (0, 1):
            tables = [rank_tails(n, copies, fixed, refine, n*copies)
                      for refine in (False, True)]
            # Enumerate once per multiset and restore the identities of the copies.
            hist = [Counter() for _ in tables[0]]
            for counts in product(range(copies+1), repeat=n):
                size = sum(counts)
                tags = (0,)*fixed+tuple(i for i, a in enumerate(counts) for _ in range(a))
                deficit = len(tags)-rank(tags) if tags else 0
                weight = prod(comb(copies, a) for a in counts)
                hist[size][deficit] += weight
                cases += 1
                weighted += weight
            for size, row in enumerate(hist):
                total = comb(n*copies, size)
                assert sum(row.values()) == total
                for table in tables:
                    for d, upper in enumerate(table[size]):
                        tail = sum(cnt for j, cnt in row.items() if j >= d)
                        assert tail <= total*upper
                        inequalities += 1
    for size in range(2, 11):
        assignments = [v for v in product((-1, 1), repeat=size) if sum(v) % 3 == 0]
        expected = (2**size+2*(-1)**size)//3
        assert len(assignments) == expected
        for v in assignments:
            # Count solutions with first bit pinned by pushing mod-three masses.
            law = [1, 0, 0]
            for c in v[1:]:
                law = [law[i]+law[(i-c) % 3] for i in range(3)]
            assert 2*law[0] == expected
    print("tag multisets, distinguished subsets, tail comparisons", cases, weighted, inequalities)


def polynomial_check():
    checks = grouped = 0
    for z in range(193):
        value = 0
        for degree in range(DEGREE+1):
            value += (-2)**degree*comb(z, degree)
            assert (value-(-1)**z)*(-1)**degree >= 0
            checks += 1
    for counts in combinations_with_replacement(range(4), 12):
        coeff = [1]+[0]*7
        for v in counts:
            coeff = [coeff[0]]+[coeff[i]-2*v*coeff[i-1] for i in range(1, 8)]
        repeated = sum(v > 1 for v in counts)
        occupied = sum(v > 0 for v in counts)
        cap = 0
        if occupied < 10 and repeated:
            cap = 6 if repeated == 1 else 1+5**9
        for degree in (5, 6, 7):
            diff = sum(coeff[:degree+1])-(-1)**sum(counts)
            assert (-1)**degree*diff >= -cap
            grouped += 1
    print("binomial inequalities, grouped checks", checks, grouped)


def norm_check():
    denoms = (137, 167, 263)
    p = prod(denoms)
    cases = wrong = overlap = 0
    errors = [0]*16
    patterns = Counter()
    for k in (8, 9, 10):
        x = 1 << (2*k)
        _, _, ordinary, _ = triangular(k, p)
        for m in (48, 240):
            for b in (1, 2):
                _, lows, shifts = addresses(m, 8*x, 128, denoms, (1, 1, b))
                for a in range(8):
                    words = {}
                    for lag in (-1, 0, 1, 2):
                        base = 3*x//4+7+m*(a+lag)
                        assert x//2 < base and base+m*max(shifts) < x
                        t = p*((base-7)//8) % x
                        direct = [pairs(base+m*step) % 2 for step in shifts]
                        read = [ordinary[(t-u//8) % x] for u in lows]
                        assert direct == read
                        wrong += sum(d != ordinary[(t+u//8) % x] for d, u in zip(direct, lows))
                        words[lag] = read
                    def arm(lag):
                        return sum(words[lag][4:]) % 2
                    target = arm(0)
                    first = arm(-1)
                    second = arm(1+first)
                    patterns[first, second] += 1
                    for table in range(16):
                        guess = table >> (2*first+second) & 1
                        errors[table] += guess != target
                    actual = words[0]
                    assert target == (sum(actual[4:6]) ^ sum(actual[6:])) % 2
                    assert target ^ target == 0
                    assert (sum(actual[4:7]) ^ sum(actual[5:])) % 2 == actual[4] ^ actual[7]
                    overlap += (sum(actual[4:7]) ^ sum(actual[5:])) % 2 != target
                    for path in product((0, 1), repeat=2):
                        replies = (first, arm(1+path[0]))
                        walsh = sum((-1)**sum((v+y)*h for v, y, h in zip(replies, path, mask))
                                    for mask in product((0, 1), repeat=2))
                        assert walsh == 4*(path == (first, second))
                    cases += 1
    assert min(errors) > 0 and len(patterns) == 4 and overlap and wrong
    print("norm paths, wrong shift signs, wrong overlap, all table errors",
          cases, wrong, overlap, errors)


def schedules(low):
    high = low*INFLATE
    for r, c in ((18, 26), (17, 51), (16, 100), (12, 1589)):
        block = 1 << r
        lengths = [block]*(c-1)+[1 << i for i in reversed(range(r))]
        size = c*block-1
        running = max_calls = max_visits = 0
        for i, w in enumerate(lengths, start=1):
            assert running % w == 0
            running += w
            max_visits = max(max_visits, running+w-1)
            max_calls = max(max_calls, i+w.bit_length()-1)
        assert running == max_visits == size and max_calls == c-1+r
        x = size*low
        floor = sum((-1)**(i+1)*x**i/factorial(i) for i in range(1, 7))
        floor -= F(".000069")+c*comb(block, 2)*(1+F(1, 2**25))*high**2+F(".002003")+F(1, 2**35)
        assert floor > F(1, 2)
        print("calls, visits, floor", max_calls, max_visits, float(floor))
    x = 6460000*high
    upper = sum((-1)**(i+1)*x**i/factorial(i) for i in range(1, 6))+F(".000001")
    assert upper < F(".499944")
    print("fixed set upper", float(upper))


def grouped_signs(low):
    # Distinct base vertices only. Bound the odd event at each vertex from
    # below by the first two factorial moments and above by the first.
    table = rank_tails(N, 1, 0, True, DEGREE)
    for copies in (1, 2, 3):
        a = b = 0
        lower, upper = -1, 1
        for j, tails in enumerate(table):
            main = comb(N, j)*(2*copies*low)**j
            if not j:
                a = b = 1
                continue
            bad = tails[1]
            cap = 1+sum(tails[d]*(deficit_price(d)-deficit_price(d-1)) for d in range(1, j+1))
            factor = 1-(copies-1)*F("48.02")*low*INFLATE**2
            lo = main*(1-bad)*DENSITY_LOW*factor**j
            hi = main*cap*(1+EPS)*INFLATE**j
            if j % 2:
                a -= hi
                b -= lo
                lower = max(a, lower)
            else:
                a += lo
                b += hi
                upper = min(b, upper)
        assert lower <= upper
        print("distinct-vertex grouping", copies, float(lower), float(upper))


if __name__ == "__main__":
    rank_check()
    polynomial_check()
    norm_check()
    low = setup()
    schedules(low)
    grouped_signs(low)

