"""A squared, weighted CRT projection for complete sparse strike laws."""

from collections import Counter
from decimal import Decimal as D
from fractions import Fraction as F
from itertools import product
from math import ceil, prod

import prime_norm_window_wheel_buchstab as draw


LOG2 = D(2).ln()
MARGIN = F(1065, 1000)
BUDGET = draw.SLOPE_BITS-2_000_000


def support(length, bits, frozen):
    target = ceil(MARGIN*length*(bits+frozen))
    degree = ceil(MARGIN*length*(bits+2))
    return target+2*degree


def ceiling(g, bits):
    a, b = 25*LOG2, bits*LOG2
    theta = (a/b)*(1-1/(2*a*a))/(1+1/(2*b*b))
    delta = D(2)*(draw.caps.N//g)*D(2)**-80
    bound = 8*draw.caps.PU*(1+delta)/theta+D(2)**-75
    assert bound < D(".0001")
    return theta, bound


def signed_compare(length, bits):
    # Increment j for one prime records the additional lift at cost j log2 p.
    total_mass = length*((D(bits)/25).ln()+D(".02"))
    mean = length*(bits+3)
    stop = BUDGET-bits
    t = max(D(0), (D(stop)/(2*mean)).ln())
    signed = 2*total_mass+(2*mean*(t.exp()-1)-stop*t)/bits
    cardinal = ceil(D(6)*total_mass)
    assert (2*D(1).exp()/6).ln()*cardinal < -100*LOG2
    return signed/LOG2, cardinal*bits


def physical():
    assert (D(2000)/25).ln()+D(".02") < D("4.41")
    assert 4*(25+1/LOG2)/2**25 < 1
    assert D("1.25506")/LOG2 < 2
    assert 2*2000+1000 < draw.SLOPE_BITS
    assert 1+16-700//2 < -300
    t = D("1.065").ln()
    for g in (192, 256):
        length = draw.caps.N//g
        assert 4*D("4.41")*length/LOG2 < 1_200_000
        tail_bits = length*(D("1.065")*t-D(".065"))/LOG2
        assert tail_bits > 96
        print("panels", g, "Chernoff exponent", f"{tail_bits:.6f}")
        for frozen in (105, 3):
            passing = []
            for b in range(700, 2001):
                size = support(length, b, frozen)
                if size <= BUDGET:
                    passing.append(b)
                assert size > ceil(MARGIN*length*(b+frozen))+b
            last = max(passing)
            assert passing == list(range(700, last+1)) and last >= 1000
            print("frozen", frozen, "limit", last,
                  "reserve", draw.SLOPE_BITS-support(length, last, frozen),
                  "next", draw.SLOPE_BITS-support(length, last+1, frozen))
        assert BUDGET < support(length, last+1, 3)
        for b in (1000, last):
            theta, bound = ceiling(g, b)
            signed, cardinal = signed_compare(length, b)
            assert signed > 0 and cardinal > BUDGET
            assert D(2)**(b-11) < D(2)**b/(b*LOG2)-2**25
            print(b, "theta", f"{theta:.11f}", "8 tries", f"{bound:.13f}",
                  "signed log2", f"{signed:.2f}", "cardinal product bits", cardinal)


def projection():
    # Three distinct categories per prime. 0 is absent, 1 and 2 are strike types.
    laws = [(F(3, 4), F(1, 6), F(1, 12)),
            (F(4, 5), F(1, 8), F(3, 40)),
            (F(5, 6), F(1, 9), F(1, 18))]
    weights = [2, 3, 5]
    counts = Counter()
    for frozen in product(range(2), repeat=3):
        # Given a nonempty cylinder, category 1 is exactly right and 2 lifts.
        good = [law[0] if not f else law[1]/(law[1]+law[2])
                for law, f in zip(laws, frozen)]
        failures = [1-q for q in good]
        cases = list(product(range(2), repeat=3))
        masses = {x: prod(a if v else q for v, a, q in zip(x, failures, good))
                  for x in cases}
        weights_used = {x: sum(w*v for w, v in zip(weights, x)) for x in cases}
        terms = {x: {row: prod((-1 if hit else (1-q)/q)
                               for hit, take, q in zip(row, x, good) if take)
                     for row in cases} for x in cases}
        sum_abs = sum(masses[row]*sum(abs(terms[x][row]) for x in cases)**2
                      for row in cases)
        assert sum_abs*prod(good) == prod(1+4*q*(1-q) for q in good)
        for limit in range(sum(weights)+1):
            selected = [x for x in cases if weights_used[x] <= limit]
            beta = sum(masses[x] for x in selected)
            k = beta/prod(good)
            values = {row: sum(terms[x][row] for x in selected) for row in cases}
            assert values[(0, 0, 0)] == k
            assert sum(masses[row]*v*v for row, v in values.items()) == k
            assert sum(masses[row]*(v/k)**2 for row, v in values.items()) == prod(good)/beta
            counts["squares"] += 1
            for x in selected:
                for y in selected:
                    union = tuple(max(i, j) for i, j in zip(x, y))
                    assert weights_used[union] <= 2*limit
                    counts["single budget fails"] += weights_used[union] > limit
                    counts["overlap"] += any(i*j for i, j in zip(x, y))
    assert counts["single budget fails"] and counts["overlap"]
    print(counts)


def positive_tail():
    # Integer weights allow exact exponential factors 2^w.
    weights = [2, 3, 4]
    caps = [3, 2, 1]
    counts = Counter()
    for actual in product(*(range(c+1) for c in caps)):
        total = sum(v*w for v, w in zip(actual, weights))
        for stop in range(1, total+1):
            exact = short = 0
            for selected in product(*(range(v+1) for v in actual)):
                weight = sum(v*w for v, w in zip(selected, weights))
                term = prod(2**(v*w)-2**((v-1)*w)
                            for v, w in zip(selected, weights) if v)
                if weight <= stop+6:
                    exact += term
                if weight <= stop:
                    short += term
            assert exact >= 2**stop
            counts["tails"] += 1
            counts["overshoot needed"] += short < 2**stop
    # Dominating only the typical atom allows spurious atypical mass.
    reference, wrong = (F(99, 100), F(1, 100)), (F(1, 10), F(9, 10))
    assert wrong[0] <= reference[0] and wrong[1]-reference[1] > F(4, 5)
    assert counts["overshoot needed"]
    print(counts)


def boxes():
    counts = Counter()
    for p, length in [(5, 4), (7, 3)]:
        for anchor in (False, True):
            def local(v, t):
                xs = [v+(i-1)*(1+2*t) for i in range(length)]
                return tuple(int(n%p == 0)+int(n%(p*p) == 0) for n in xs)
            def hist(size):
                starts = (1,) if anchor else range(size)
                return Counter(local(v, t) for v, t in product(starts, range(size)))
            base = hist(p*p)
            box = 8*p*p+3
            finite = hist(box)
            exact_total, finite_total = sum(base.values()), sum(finite.values())
            for row, amount in base.items():
                ratio = F(finite[row]*exact_total, finite_total*amount)
                assert abs(ratio-1) <= F(3*p*p, box)
                counts["atoms"] += 1
            by_base = Counter()
            for row, amount in base.items():
                by_base[tuple(min(1, v) for v in row)] += amount
            for row, amount in by_base.items():
                if any(row):
                    assert 1-F(base[row], amount) <= F(sum(row), p)
                    counts["cylinders"] += 1
                    counts["common"] += all(row)
            assert any(F(finite[r], finite_total) > F(n, exact_total)
                       for r, n in base.items())
    assert counts["common"]
    print(counts)


if __name__ == "__main__":
    projection()
    positive_tail()
    boxes()
    physical()
