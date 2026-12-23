"""Conditional global ranks, joint wheel Selberg squares and physical limits."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd, lcm, prod

from prime_norm_window_wheel_singleton import chi, factor


def cyclic():
    # F=base+4v+8y, y=c+2(h+5A) and the raw period is 2*5*3.
    base, period, wheel, ranks = 9, 3, 5, 3
    length = 2*wheel*period
    density = Counter()
    checked = ties = 0
    for prefix in (0, 1):
        start = base+4*prefix
        good = [y for y in range(length) if (17+72*(start+8*y)) % wheel]
        assert len(good) == 24
        histogram = Counter(((y-x) % length, (z-x) % length)
                            for x, y, z in product(good, repeat=3))
        for delta1, delta2 in product(range(length), repeat=2):
            offsets = (0, delta1, delta2)
            distinct = len({d % wheel for d in offsets})
            expected = length//wheel*(wheel-distinct)
            assert expected == histogram[delta1, delta2]
            density[expected] += 1
            for slope in range(period):
                labels = []
                for y in good:
                    initial = [(y+d) % length for d in offsets]
                    if any(j not in good for j in initial):
                        continue
                    actual = [j % 10+10*((j//10+slope*r) % period)
                              for j in initial for r in range(ranks)]
                    # Re-anchor at rank 1 of the first panel for the joint formula.
                    anchor = actual[1]
                    by_offset = [(anchor+d+10*(r-1)*slope) % length
                                 for d in offsets for r in range(ranks)]
                    assert actual == by_offset
                    checked += 1
                    if slope == 1 and delta1 % 4 == 0:
                        scores = [(2*j-length)**2 for j in actual]
                        chosen = sorted(range(9), key=lambda i: (scores[i], i))[:3]
                        rank = sum((scores[j], j) < (scores[1], 1) for j in range(9))
                        assert (1 in chosen) == (rank < 3)
                        ties += scores.count(scores[1]) > 1
                        labels.append((anchor, rank < 3))
                if labels:
                    bits = [v for _, v in sorted(labels)]
                    assert sum(a != b for a, b in zip(bits, bits[1:])) <= 4*8
    assert len(density) == 3 and ties
    assert not any(all((x+d) % 5 for d in range(5)) for x in range(5))
    print("joint vectors", checked, "offset weights", dict(density), "top ties", ties)


def longer_lists():
    period = 101
    offsets = (0, 1, 5, 7, 16, 25, 50, 93, 100)
    maximum = tied = checked = 0
    for slope, offset in product(range(period), offsets):
        shifts = [(d+i*slope) % period for d in (0, offset) for i in range(4)]
        flags = []
        for q in range(period):
            values = [2+7*((q+j) % period) for j in shifts]
            scores = [(2*v-707)**2 for v in values]
            chosen = sorted(range(8), key=lambda i: (scores[i], i))[:2]
            # Compare with the reference by factoring the difference of squares.
            count = 0
            for j in shifts[1:]:
                gap = 7*(j-period*int(q+j >= period))
                count += gap*(2*(2+7*q)+gap-707) < 0
            flags.append(count < 2)
            assert flags[-1] == (0 in chosen)
            tied += scores.count(scores[0]) > 1
            checked += 1
        maximum = max(maximum, sum(a != b for a, b in zip(flags, flags[1:])))
    assert 0 < maximum <= 3*7
    oscillating = [(2+7*q) % 2 for q in range(period)]
    flips = sum(a != b for a, b in zip(oscillating, oscillating[1:]))
    assert flips == 100 and flips > 3*7 and tied > 0
    print("longer lists, tied, max changes, parity", checked, tied, maximum, flips)


def local(p, values, spatial):
    removed = {v % p for v in values} if p in (5, 7, 11) else {0}
    u = F(p-len(removed), p-1)
    assert 0 in removed and u > 0
    if spatial:
        zero = p+(p-1)*chi(p)
        count = sum((x*x+2*y*y) % p in removed for x, y in product(range(p), repeat=2))
        assert count == zero+(len(removed)-1)*(p-chi(p)) and count <= 21*p
        original, actual = F(zero, p*p), F(count, p*p)
    else:
        original, actual = F(1, p), F(len(removed), p)
    assert 1-actual == (1-original)*u
    return actual, original/(1-original), 1/u-1


def squares():
    level = 65
    factors = {n: tuple(p for p, _ in factor(n)) for n in range(1, level+1)
               if gcd(n, 6) == 1 and all(e == 1 for p, e in factor(n))}
    primes = {p for fs in factors.values() for p in fs}
    checks = 0
    for spatial, values in product((False, True), ((0,), (0, 1, 2), (0, 5, 10, 11))):
        data = {p: local(p, values, spatial) for p in primes}
        g = {n: prod(data[p][0] for p in fs) for n, fs in factors.items()}
        h = {n: prod(data[p][0]/(1-data[p][0]) for p in fs) for n, fs in factors.items()}
        old = {n: prod(data[p][1] for p in fs) for n, fs in factors.items()}
        extra = {n: prod(data[p][2] for p in fs) for n, fs in factors.items()}
        by_lcm = Counter()
        for a, b in product(factors, repeat=2):
            if lcm(a, b) <= level:
                by_lcm[lcm(a, b)] += old[a]*extra[b]
        assert by_lcm == h
        total = sum(h.values())
        weights = {}
        for n, fs in factors.items():
            inner = sum(v for m, v in h.items() if n*m <= level and gcd(n, m) == 1)
            weights[n] = (-1)**len(fs)*F(h[n], g[n])*inner/total
            assert abs(weights[n]) <= 1
        assert weights[1] == 1
        expanded = sum(weights[a]*weights[b]*prod(g[p] for p in set(factors[a]+factors[b]))
                       for a, b in product(factors, repeat=2))
        assert expanded == 1/total
        checks += len(factors)**2
    print("square terms", checks, "local primes", len(primes))


def physical():
    positions = 9834280
    gain = F(10289, 1000)
    ln2 = F(6931, 10000)
    # The average log of the extra radical is <= 1187.5 log 2.
    loss = F(19*5*25, 2)
    assert (3005000-loss-3000000)*ln2 > 4
    for z, fraction, spatial in ((3005000, 292, True), (62857000, 14, False)):
        denom = (z-loss)*ln2-4*int(spatial)
        rate = 3*gain/denom
        chance = rate*positions/fraction
        assert chance < F(1, 2)-F(1, 100000)
        print("spatial", spatial, "rate, chance, necessary count",
              float(rate), float(chance), float(1/(2*rate)))
    assert 11**20 < 2**70 and 420*8*256 < 2**20
    assert 1+F(7, 10)*3005000 < 2**22
    assert 1+62857000 < 2**26
    for k in (0, 6900000):
        b = 11073092+k
        for a in (0, 245000):
            changes = 5+k+245000-a
            assert 2*(3+a+2*3005000) <= 3*b
            angular = 3*b//2-3*k-2*3005000-245000-20-70-24-40*22
            scalar = 132877108-a-changes-2*62857000-70-24-38*26
            assert min(angular, scalar) > 3500
            print("k a, rounding bits", k, a, angular, scalar)

    # Bounds rounded outwards for the same wheel factor and log of two.
    low = F("10.288011288666")
    high = F("10.288011653244")
    lower = 3*low/(332192809*F("0.693147180559946"))
    upper = 3*high/(332192808*F("0.693147180559945"))
    assert upper/lower-1 < F(1, 10**7)
    margin = 173058915-6900000-166096436-24
    assert margin > 62000
    print("GRH low, high, ratio excess, half/high, bits",
          float(lower), float(upper), float(upper/lower-1), float(1/(2*upper)), margin)
    assert F(1, 332192808) < F(3011, 10**12)
    assert F(1, 2)-3730207*upper > F(1, 10**8)
    univariate = 1+positions*(2*10**6+1)
    joint = positions**2*(10**6+1)
    assert univariate < 2**45 and joint < 2**67
    print("exact-wheel ratio excess", float(F(1, 332192808)),
          "run caps, degree one million", univariate, joint)
    # A high-frequency feature can alternate after fixing the original wheel.
    assert all((i*35) % 2 == i % 2 for i in range(64))


if __name__ == "__main__":
    cyclic()
    longer_lists()
    squares()
    physical()
