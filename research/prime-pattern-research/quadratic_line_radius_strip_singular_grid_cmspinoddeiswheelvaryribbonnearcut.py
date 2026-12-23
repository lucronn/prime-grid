"""Finite-cut projection checks on four complete local factors, and target bounds."""

from decimal import Decimal as Dec, getcontext
from fractions import Fraction
from itertools import combinations
from math import prod


def projections(slot):
    primes = (7, 17, 23, 31)
    period = prod(primes)
    total = sum(2*period//p for p in primes)
    mass = Fraction(total, period)
    roots = {}
    for p in primes:
        step = pow(2, 166094356, p)
        start = 7*pow(2, 2045, p)+3+6*slot
        roots[p] = {i for i in range(p) if ((1+(start+6*i)*step)**2-2) % p == 0}
        assert len(roots[p]) == 2

    # Tables hold sums of the unnormalized integer polynomial times the period.
    moduli = [1, *primes, *(p*q for p, q in combinations(primes, 2))]
    tables = {m: [0]*m for m in moduli}
    for i in range(period):
        z = sum(i % p in roots[p] for p in primes)
        value = (z-2)*((z+1)*period-2*total)
        for m, table in tables.items():
            table[i % m] += value

    mean = Fraction(tables[1][0], period**2)
    squares = sum(Fraction(4, p*p) for p in primes)
    assert mean == 4*mass-2-mass**2-squares
    first = {}
    failures = 0
    for p in primes:
        for i, value in enumerate(tables[p]):
            centered = int(i in roots[p])-Fraction(2, p)
            projected = Fraction(value*p, period**2)-mean
            assert projected == -Fraction(4, p)*centered
            first[p, i] = projected
            failures += projected != 0
    pairs = 0
    for p, q in combinations(primes, 2):
        for i, value in enumerate(tables[p*q]):
            xp = int(i % p in roots[p])-Fraction(2, p)
            xq = int(i % q in roots[q])-Fraction(2, q)
            projected = Fraction(value*p*q, period**2)-mean-first[p, i % p]-first[q, i % q]
            assert projected == 2*xp*xq
            pairs += 1
    assert failures == sum(primes)
    print("slot, period, nonzero singles, pair projections", slot, period, failures, pairs)


def positivity():
    negatives = 0
    for numerator in range(100, 201):
        for z in range(16):
            value = (z-2)*((z+1)*100-2*numerator)
            assert value >= 0 and (z or value == 4*numerator-200)
            negatives += value-1 < 0
    assert negatives > 0
    print("grid", 101*16, "lower shift failures", negatives)


def bounds():
    getcontext().prec = 60
    lo, hi = Dec("135.5"), Dec("373.25")
    s, t = lo*Dec(2).ln(), hi*Dec(2).ln()
    error = (1/s-1/t+3/(2*s*s)+1/(2*t*t))/40
    central = (hi/lo).ln()
    lower = central-error
    assert 1 < lower < central+error < 2
    print("mass", lower, central+error)
    gap = (lower-1)**2
    epsilon = 8*(Dec(2)**(-2*lo)+2*Dec(2)**(2*hi-1020))
    for bits in (484, 485):
        price = epsilon*Dec(2)**(Dec(bits+26)/2)
        ceiling = Dec(".5")-(gap-price)/(4*lower-2)
        assert (ceiling < Dec(".5")) == (bits == 484)
        print("bits, gap, error, bound", bits, gap, price, ceiling)


if __name__ == "__main__":
    bounds()
    positivity()
    for slot in (0, (1 << 26)-2):
        projections(slot)
