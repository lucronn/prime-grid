"""Reprice complete-list occupancy under the shift-48 gate law."""

from decimal import Decimal, localcontext
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import prod

from gfn_theta_pair_gate import SCALE, TRIPLE, charges, neighbor_caps, pair_check
from structure import progression_primes


SIZE = 6_151_504
MASS = F("1.06")
COEFFICIENT = F(".283")
RESIDUAL = F("7.21e-9")


def negative_exp(x, terms=26):
    """Rational lower and upper bounds on exp(-x) for 0 <= x <= 3."""
    assert 0 <= x <= 3 and terms >= 4 and terms % 2 == 0
    term = total = F(1)
    for j in range(1, terms+1):
        term *= -x/j
        total += term
    return total-term*x/(terms+1), total


def gates():
    positions = [q >> 23 for q in progression_primes(1 << 23, 1 << 40) if q > 1 << 32]
    assert len(positions) == 9704
    pair = pair_check(positions)
    _, components = charges(positions, 3, TRIPLE)
    z = F(components[1], SCALE)
    cap = neighbor_caps(TRIPLE)
    row = F(sum(x*y for x, y in zip(cap, components)), SCALE)
    triple = MASS*row/(3*(1-z))
    remainder = F(512, 511)*z*MASS**4/(24*(1-5*z))
    available = negative_exp(MASS)[0]
    assert pair+triple < COEFFICIENT < F(".34") < available
    assert remainder < RESIDUAL
    print("Pair plus triple, four-row, available", *map(float, (pair+triple, remainder, available)))


def controls():
    checked = at_least_one = 0
    cache = {n: negative_exp(F(n, 20), 14) for n in range(22)}
    for numerators in combinations_with_replacement(range(21), 6):
        n = sum(numerators)
        if not 0 < n <= 21:
            continue
        # Direct independent miss, compared to the lower exponential enclosure.
        miss = F(prod(20-j for j in numerators), 20**6)
        square = F(sum(j*j for j in numerators), 400)
        assert miss <= cache[n][0]*(1-square/2)
        checked += 1
        at_least_one += n >= 20
    assert at_least_one
    # At T=3 the same coefficient need not hold.
    assert F(7, 8)**24 > negative_exp(F(3))[1]*(1-F(24, 2*64))
    print("Direct slates, old union coefficient nonpositive", checked, at_least_one)


def dec(x):
    return Decimal(x.numerator)/x.denominator


def projection():
    for density in [F(1), F(".99")]:
        p = F("1.781072417990197")*32*density/333_192_839
        mass = SIZE*p
        assert 1 < mass <= MASS
        lower, upper = negative_exp(mass)
        second = mass*p
        floor = 1-upper+(lower-COEFFICIENT)*second/2-RESIDUAL
        gap = upper*(1+second/(2*(1-p)))-lower-(lower-COEFFICIENT)*second/2+RESIDUAL
        assert gap < F("4e-8") and p < floor
        t = dec(mass)
        independent = 1-(1-dec(p))**SIZE
        other = 1-(-t).exp()*(1-dec(second)/2)-dec(COEFFICIENT*second/2+RESIDUAL)
        assert dec(floor) <= other < dec(floor)+Decimal("1e-25")
        assert 0 < independent-dec(floor) < dec(gap)
        print("Density, T, independent, lower, gap ceiling", dec(density), t,
              independent, dec(floor), dec(gap))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    with localcontext() as context:
        context.prec = 48
        gates()
        controls()
        projection()
