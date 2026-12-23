"""Heterogeneous block concentrations on a single 22-answer interval."""

from decimal import Decimal as D, localcontext
from fractions import Fraction
from math import prod

from gfn_theta_line import L
from gfn_theta_rectangle_arms import RISK, TARGET, YEAR, fees


MAX_MASS = D("1.2")
VISITS = 5498425
COUNT = 2**22


def cosh(x):
    return (x.exp()+(-x).exp())/2


def envelope(t, c):
    # With r large coordinates and one small coordinate, solve for the
    # two values at fixed sum t and fixed squared sum c*t^2.
    r = c.denominator//c.numerator
    concentration = D(c.numerator)/c.denominator
    tilt = (max(D(0), (r+1)*concentration-1)/r).sqrt()
    large = t*(1+tilt)/(r+1)
    small = t-r*large
    assert abs(small**2+r*large**2-concentration*t**2) < D("1e-48")
    assert small >= -D("1e-48") and large >= small
    return (-t).exp()*cosh(small)*cosh(large)**r


def partitions(total, maximum, slots):
    if not total:
        yield ()
    elif slots:
        for a in range(min(total, maximum), 0, -1):
            for rest in partitions(total-a, a, slots-1):
                yield (a,)+rest


def controls():
    checked = equal = 0
    for n in (8, 12, 16, 20):
        t = D("0.82")
        lookup = [cosh(t*i/n) for i in range(n+1)]
        for parts in partitions(n, n, 23):
            c = Fraction(sum(i*i for i in parts), n*n)
            exact = (-t).exp()*prod(lookup[i] for i in parts)
            upper = envelope(t, c)
            assert exact <= upper+D("1e-48")
            equal += abs(exact-upper) < D("1e-48")
            checked += 1
    # At c=1/2 compare (.5,.5) to a mass on all 23 positions.
    big = (1+(D(22)*(D(23)/2-1)).sqrt())/23
    small = (1-big)/22
    assert abs(big**2+22*small**2-D(".5")) < D("1e-48")
    assert cosh(t*big)*cosh(t*small)**22 < cosh(t/2)**2
    print("Partition fixtures, equality", checked, equal)


def loss(bits):
    start = 2**(bits-23)
    square = D(COUNT)/(2*L*(start-1))
    joint = 2*MAX_MASS**2/(start-3)
    print("Cut, square, signed, total", bits, square, joint, RISK+square+joint)
    return RISK+square+joint+D("1e-40")


def price():
    sizes = [2**r for r in range(21, -1, -1)]+[1]
    assert sum(sizes) == COUNT
    concentration = Fraction(sum(i*i for i in sizes), COUNT**2)
    print("Uniform concentration", concentration, float(concentration))
    for bits in (36, 37):
        debit = loss(bits)
        for density in (D(1), D(".99")):
            p = density*D("1.781072417990197")*bits/333192839
            t = p*COUNT
            miss = prod((1+(1-2*p)**s)/2 for s in sizes)
            assert abs(miss-(1-p)*(1-(1-2*p)**COUNT)/(2*t)) < D("1e-48")
            hidden = (1-(1-4*p)**(COUNT//2))/2
            assert hidden < D(".41")
            print("Density, total, equal independent net, concentrated upper",
                  density, *(str(v)[:18] for v in (t, 1-debit-miss, hidden)))
            if bits == 36:
                continue
            certified = 1-debit-envelope(t, Fraction(34, 100))
            coarse = 1-debit-(-t+D(".17")*t*t).exp()
            assert certified >= coarse >= TARGET

            def lower(ppm):
                return 1-debit-envelope(t, Fraction(ppm, 10**6))

            low, high = 340000, 500000
            while low+1 < high:
                mid = (low+high)//2
                if lower(mid) >= TARGET:
                    low = mid
                else:
                    high = mid
            assert lower(low) >= TARGET > lower(high)
            print("Coarse, sharp, max passing ppm, adjacent", str(coarse)[:18], str(certified)[:18],
                  low, *(str(lower(i))[:18] for i in (low, high)))
    for fee in fees(40*L-1, 332200718):
        fixed = fee+30
        budget = YEAR-fixed
        print("Fixed, budget, per question, per visit", *(round(v, 9) for v in
              (fixed, budget, budget/22, budget/VISITS)))
    print("Savings vs AP lattice, vs old prime ranks", 1-VISITS/5821199, 1-VISITS/5377103)


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 60
        controls()
        price()
