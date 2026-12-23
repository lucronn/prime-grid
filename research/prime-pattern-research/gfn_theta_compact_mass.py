"""Audit success bounds for fixed-weight shift-44 rectangle probes."""

from fractions import Fraction as F
from itertools import combinations
from math import comb

from gfn_theta_rectangle_arms_audit import M, SIDE, upper_exp


TAKE = 2048
U = F(".000154190")
TMAX = F("1.2")


def slice_chance(n, s):
    p = F(s, n)
    d = F(2*s*(n-s), n*(n-1))
    return d, d*(1+p)/2


def characters():
    n, s = SIDE, TAKE
    d, _ = slice_chance(n, s)
    denominator = 1
    last, current = 0, 1
    equal = []
    for w in range(n+1):
        if w <= 12:
            signed = sum((-1)**j*comb(w, j)*comb(n-w, s-j) for j in range(w+1))
            assert current*comb(n, s) == signed*denominator
        if 0 < w < n:
            gap = (denominator-current)*d.denominator-2*d.numerator*denominator
            assert gap >= 0
            if gap == 0:
                equal.append(w)
        else:
            assert denominator == current == 1
        numerator = (n-2*s)*current-(n-w+1)*last
        assert numerator % (w+1) == 0
        last, current = current, numerator//(w+1)
        denominator = denominator*(n-w)//(w+1)
    assert equal == [2, n-2]
    assert comb(n, s)*(1-2*d) > 1 << (n//2)
    assert F(s, n)*d < F(".334")
    print("Weights and equality", n+1, equal)


def cycle(n, pair_x, pair_y):
    return sum(1 << (n*x+y) for x in pair_x for y in pair_y)


def small(n, s):
    # Include both orientations of every axis selection.
    full = (1 << (n*n))-1
    arms = []
    for xs in combinations(range(n), s):
        rows = cycle(n, xs, range(n))
        for ys in combinations(range(n), s):
            cols = cycle(n, range(n), ys)
            first = rows & cols
            arms.append((first, cols ^ first, full ^ cols))
            arms.append((first, rows ^ first, full ^ rows))

    def successes(value):
        return sum(((value & a).bit_count() | (value & b).bit_count()
                    | (value & c).bit_count()) & 1 for a, b, c in arms)

    d, a = slice_chance(n, s)
    pairs = list(combinations(range(n), 2))
    cycles = {cycle(n, x, y) for x in pairs for y in pairs}
    minima = {}
    cases = 0
    for t in ([1, 2, 3, 4] if n == 4 else [2, 4]):
        if n == 6 and t == 4:
            values = cycles
        else:
            values = (sum(1 << cell for cell in cells)
                      for cells in combinations(range(n*n), t))
        least = len(arms)
        for value in values:
            count = successes(value)
            if t % 2:
                assert count == len(arms)
            if value in cycles:
                assert count == d*d*len(arms)
            least = min(least, count)
            cases += len(arms)
        minima[t] = F(least, len(arms))
    assert minima[2] == a
    if n == 4:
        assert minima[4] == 0
    print("Axes, cases and minima", n, cases, minima)


def factorial_bound():
    for k in (512, 513, 1024, 65535, 1 << 32):
        for enabled in (1, 2, 3):
            upper = 1-F(enabled, k)+F(2*comb(enabled, 2), k*k)
            ratio = upper/F(k-1, k)**enabled
            assert ratio-1 <= F(4, (k-1)**2)
    assert 4*(512-1)-(3*512+1) > 0
    return TMAX**3/(1-4*U)


def scores():
    d, a = slice_chance(SIDE, TAKE)
    c = d*d
    assert a > F(".334") and c > F(".147")
    third = factorial_bound()
    tail4 = third/24
    tail6 = third/120
    tailn = third/(SIDE*(SIDE-1)*(SIDE-2))
    draws = F(SIDE*(SIDE+1)-2, 1 << 128)
    debit = F(".0040042001")+M*F("1.919270195e-11")+draws
    omission = TMAX*17000/(SIDE*SIDE)
    print("Pair, generic and omission", *map(float, (a, c, omission)))
    print("Tail at 4, 6 and full axis", *map(float, (tail4, tail6, tailn)))
    for rho in [F(1), F(".99")]:
        t = M*F("1.781072417990197")*32*rho/333192839
        hit = 1-upper_exp(t)-2*U
        odd = (1-upper_exp(2*t))/2-2*TMAX**2*U/(1-2*U)
        base = odd+a*(hit-odd)-(a-c)*tail4-debit
        zero = base-c*tailn
        trimmed = zero-omission
        short = base-c*tail6-omission
        assert zero > trimmed > short > F(".500087571661")
        print("Density, full, trimmed, short", *map(float, (rho, zero, trimmed, short)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    characters()
    small(4, 2)
    small(6, 4)
    scores()
