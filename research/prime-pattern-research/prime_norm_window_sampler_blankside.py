"""Two-sided approximations to a blank observation, on finite product laws."""

from fractions import Fraction as F
from itertools import product
from math import prod

from flint import arb, ctx


def price(z, variance, extra):
    two = arb(2)
    t = (1+arb(z*extra)/variance).log()
    assert extra*t > z
    delta = ((arb(variance)/z**2)*(t.exp()-1-t)-extra*t/z).exp()
    hard = extra*delta/(24*(1-delta)**2)
    multiplier = arb(variance)/z**2*((t/2).exp()-1)**2
    smooth = multiplier*delta/(1-delta.sqrt())**2
    bits = [-v.log()/two.log() for v in (delta, hard, smooth)]
    print("z, extra, tail bits, sharp cutoff bits, ramp bits", z, extra, *map(float, bits))
    return smooth


def record():
    two = arb(2)
    variance = 2_845_000_000
    for extra, claimed in ((300_000, 19), (400_000, 36), (500_000, 58),
                           (700_000, 118), (900_000, 198), (1_200_000, 356)):
        smooth = price(32, variance, extra)
        assert smooth < two**-claimed
    for extra in (500_000, 700_000, 900_000):
        smooth = price(40, variance+40*811_000, extra)
        assert 1+(1+two**40)*smooth < 3


def identities():
    # One binary exclusion event at each independent symbol.
    periods = (5, 7, 11)
    excluded = (2, 3, 4)
    rates = tuple(map(F, excluded, periods))
    weights = tuple(p.bit_length() for p in periods)
    words = tuple(product((0, 1), repeat=len(periods)))
    mass = {x: prod(r if b else 1-r for b, r in zip(x, rates)) for x in words}
    cost = {x: sum(w*b for w, b in zip(weights, x)) for x in words}
    alpha = mass[(0, 0, 0)]
    tests = failures = partial = 0
    for smooth, level in product((False, True), range(1, 14)):
        def profile(w):
            if smooth:
                return max(0, 1-F(3, 2)**(w-level))
            return int(w <= level)
        coeff = {x: profile(cost[x]) for x in words}
        mean = sum(mass[x]*coeff[x] for x in words)
        norm = sum(mass[x]*coeff[x]**2 for x in words)/mean**2
        influence = 0
        for i, r in enumerate(rates):
            for x in words:
                if x[i] == 0:
                    change = coeff[x]-profile(cost[x]+weights[i])
                    influence += r*mass[x]*change**2/mean**2
        upper = {}
        lower = {}
        for x in words:
            centered = tuple((r-b)/(1-r) for b, r in zip(x, rates))
            kernel = sum(coeff[y]*prod(c for c, b in zip(centered, y) if b)
                         for y in words)
            upper[x] = (alpha*kernel/mean)**2
            lower[x] = (1-sum(x))*upper[x]
            assert lower[x] <= int(not any(x)) <= upper[x]
            failures += int(upper[x] > 0 and any(x))
            tests += 1
        assert sum(mass[x]*upper[x] for x in words) == alpha*norm
        assert sum(mass[x]*(upper[x]-lower[x]) for x in words) == alpha*influence
        assert 0 <= norm-1 <= influence
        if not smooth:
            cov = sum(mass[x]*(sum(x)-sum(rates)) for x in words if cost[x] > level)
            assert cov == influence*mean**2
        else:
            mgf = sum(mass[x]*F(3, 2)**(2*(cost[x]-level)) for x in words)
            q = sum(r*(F(3, 2)**w-1)**2 for r, w in zip(rates, weights))
            assert influence*mean**2 <= mgf*q
        # Forced symbol 1 modulo 3, optional independent late square modulo 13.
        cycle = 13*prod(periods)
        checks = {1, 8, 31, 127, 503, cycle}
        counts = {x: 0 for x in words}
        for j in range(1, cycle+1):
            x = 1+3*(j-1)
            key = tuple(int(x % p < d) for p, d in zip(periods, excluded))
            counts[key] += int(x % 13 != 0)
            if j in checks:
                scale = F(13, 12)
                actual = scale*counts[(0, 0, 0)]
                lo = scale*sum(counts[x]*lower[x] for x in words)
                hi = scale*sum(counts[x]*upper[x] for x in words)
                assert lo <= actual <= hi
                if j == cycle:
                    assert actual == j*alpha and hi-lo == j*alpha*influence
                partial += 1
    print("blank inequalities, off-record upper leaks, interval checks",
          tests, failures, partial)


if __name__ == "__main__":
    identities()
    with ctx.workprec(192):
        record()
