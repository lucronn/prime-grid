"""Two-adic obstruction for all integer parameters on the occupied Gaussian curve."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import gcd, isqrt

from prime_norm_window_wheel_quarticgaussian import value
from prime_norm_window_wheel_quarticoccupied import cube_root
from prime_norm_window_wheel_quarticthreeforms import LOW, HIGH


def v2(n):
    assert n
    return (n & -n).bit_length()-1


def threshold(a):
    return (24*a+184+49)//50


def stronger(a):
    return (18*a+133+37)//38


def refined(a):
    return (15*a+118+31)//32


def norm(x, v, w, u):
    first = 1+v*x*x//2-3*w**4//8-u*u//2
    second = u*(1-3*w*w//4)+w**3
    return first*first+second*second


def data(a, d, b, v, t):
    lam = Q(2)**(a-2*d)
    mu = min(0, 4+3*(a-2*d))
    unit = Q(2)**mu
    c = 4*v*lam**2-3*b**4
    raw = ((7*b**6-8*v*lam**2*b**2-16*t*lam**3)/unit,
           (6*b**5-16*v*lam**2*b)/unit,
           (15*b**4-8*v*lam**2)/unit,
           (c*c-64*lam**4)/unit**2)
    assert all(n.denominator == 1 for n in raw)
    return (2*d+mu, *map(int, raw))


def identity():
    checks = 0
    for d, b, v, t in product(range(4, 11), (1, 3, -5), (-239, -1, 0, 4, 239), (-1, 1)):
        w = b << d
        for a in range(2*d-4, 2*d+5):
            power, c, slope, second, last = data(a, d, b, v, t)
            for u in (-6, 0, 2, w, -3*w, w+(2 << d), w-(8 << d)):
                r = Q(u-w, 1 << d)
                reduced = 4*r**3*(4*b+r)+(1 << power)*(c+slope*r+second*r*r)
                reduced += Q(2)**(2*power-2)*last
                assert reduced == Q(norm(1 << a, v, w, u)-value(a, v, t), 1 << (4*d-4))
                checks += 1
    print("Rational expansions", checks)


def forced(b, hbits, c, slope, second, last, maximum, stats):
    period = 1 << hbits
    k = c-4*b*slope
    h = cube_root(-c*pow(b, -1, period), hbits)
    h = min((h, h-period), key=abs)
    z, rem = divmod(b*h**3+c, period)
    assert not rem and c % 2 and k % 2
    left = b*z-k*h
    right = z+h**4+4*slope*h+16*period*second*h*h+256*period**2*last
    assert b*right == left+period*(h*z+16*b*second*h*h+256*b*period*last)
    assert left % period or right % (2*period)
    if h*h <= maximum:
        assert abs(left) < period and right % (2*period)
        stats["small leading roots"] += 1
    # Lift the odd cubic root one more block. This must evade the first two tests.
    correction = -right*pow(3*b*h*h, -1, period) % period
    high = h+period*correction
    z2 = (b*high**3+c)//period
    assert (z2+high**4+4*slope*high) % period == 0
    assert z2 % 2 and abs(b*z2-k*high) >= period and high*high > maximum
    stats["second lifts"] += 1


def synthetic():
    stats = Counter()
    for a in (*range(540, 546), *range(810, 816)):
        x = 1 << a
        values = {threshold(a)+i for i in range(3)} | set(range(a//2-1, a//2+3))
        for d in sorted(values):
            lam = Q(2)**(a-2*d)
            scale = max(1, lam)
            largest = isqrt(int(25*lam))
            if largest % 2 == 0:
                largest -= 1
            for b, v, t in product(sorted({1, -1, largest, -largest}), (-239, -4, 1, 3, 239), (-1, 1)):
                power, c, slope, second, last = data(a, d, b, v, t)
                assert c % 2
                assert abs(c) < 2**18*scale**3
                assert abs(c-4*b*slope) < 2**20*scale**3
                assert power-10 >= 174+24*max(a-2*d, 0)
                assert d+power-8 > a+5
                w = b << d
                for u in (0, 2, -(1 << (d-1)), 1 << (d+1), w, -3*w, w+(2 << d), w-(8 << d)):
                    exact = norm(x, v, w, u)-value(a, v, t)
                    assert exact
                    if u == w or u == -3*w:
                        assert v2(exact) == 4*d-4+power
                    else:
                        first = 2+3*(v2(u-w)-d)+v2(u+3*w)-d
                        assert first < power and v2(exact) == 4*d-4+first
                    stats["valuations"] += 1
                stats["curves"] += 1
                hbits, rem = divmod(power-10, 3)
                if not rem:
                    maximum = 160**2*scale**2*(1 << hbits)
                    forced(b, hbits, c, slope, second, last, maximum, stats)
    assert stats["small leading roots"] > 0
    print("Synthetic", dict(stats))


def third_lifts():
    count = 0
    for a in range(1000, 1012):
        depths = {stronger(a)+j for j in range(3)} | {(a-28)//2+j for j in range(-2, 3)}
        for d in sorted(depths):
            assert 2*d <= a
            lam = 1 << (a-2*d)
            bits, rem = divmod(2*d-10, 3)
            if rem:
                continue
            period = 1 << bits
            assert period >= max(2**280, 2**41*lam**6)
            if lam <= 2**28:
                assert period >= 2**56*lam**8
            largest = (isqrt(25*lam)-1) | 1
            for b, v, t in product((1, -1, 3, -largest), (-239, 1, 3, 239), (-1, 1)):
                _, c, slope, second, last = data(a, d, b, v, t)
                k = c-4*b*slope
                p = k+16*b*b*second
                assert p == 223*b**6-72*v*lam**2*b*b-16*t*lam**3
                assert abs(c) < 2**18*lam**3 and abs(p) < 2**22*lam**3
                assert gcd(p*c, b) == 1
                if abs(b) == 1 and lam >= 2**29:
                    assert min(abs(p), abs(c)) > 15*lam**3
                h = cube_root(-c*pow(b, -1, period), bits)
                for depth in (1, 2):
                    residual = (b*h**3+c+period*(h**4+4*slope*h)
                                +16*period**2*second*h**2+256*period**3*last)
                    digit, rem = divmod(residual, period**depth)
                    assert not rem
                    h += period**depth*(-digit*pow(3*b*h*h, -1, period) % period)
                z = (b*h**3+c)//period
                quotient, rem = divmod(b*z-k*h, period)
                assert not rem and quotient % 2
                g = z+h**4+4*slope*h+16*period*second*h*h+256*period**2*last
                assert g % period**2 == 0
                diff = b*b*h*quotient-p*c
                assert diff == b**3*h*(g//period)-period*(p*z+b*h*h*quotient+256*b**3*last*h)
                assert not diff % period and h*h > 136**2*lam**2*period
                count += 1
    print("Third-block roots and residual identities", count)


def fourth_lifts():
    outcomes = Counter()
    for a in range(1000, 1012):
        centers = (refined(a), (18*a+31)//38, (a-28)//2)
        depths = {center+j for center in centers for j in range(-2, 4)}
        for d in sorted(depths):
            bits, rem = divmod(2*d-10, 3)
            if rem or d < refined(a):
                continue
            period = 1 << bits
            q = 1 << (a-2*d)
            assert bits % 2 == 0 and period >= max(2**280, 2**36*q**5)
            if q < 2**28:
                assert period >= 2**56*q**8
            else:
                assert min(2*period, 256*q**6) >= 2**36*q**5
            large = (isqrt(25*q)-1) | 1
            for b, v, t in product((1, -3, large, -large), (-239, 0, 1, 239), (-1, 1)):
                _, c, slope, second, last = data(a, d, b, v, t)
                k = c-4*b*slope
                p = k+16*b*b*second
                reduced = (1561*b**10-2288*v*q*q*b**6-3680*t*q**3*b**4
                           +576*v*v*q**4*b*b+1280*t*v*q**5)
                assert p*c == b*b*reduced+256*q**6
                assert abs(reduced) < 2**35*q**5

                # Newton on the odd derivative doubles the precision on each pass.
                h = cube_root(-c*pow(b, -1, period), bits)
                for modulus in (period**2, period**4):
                    f = (b*h**3+c+period*(h**4+4*slope*h)
                         +16*period**2*second*h*h+256*period**3*last)
                    derivative = 3*b*h*h+period*(4*h**3+4*slope)+32*period**2*second*h
                    h = (h-f*pow(derivative, -1, modulus)) % modulus
                z, rem = divmod(b*h**3+c, period)
                assert not rem and z % 4 == 3
                g = z+h**4+4*slope*h+16*period*second*h*h+256*period**2*last
                assert g % period**3 == 0
                quotient, rem = divmod(b*z-k*h, period)
                assert not rem and quotient % 4 == h % 4
                m = -(p*z+b*h*h*quotient+256*b**3*last*h)
                assert m % 4 == 2 and b*h**3 % 4 == 1
                lhs = b*b*(h*quotient-reduced)
                assert lhs == period*m+256*q**6+b**3*h*(g//period)
                assert (lhs & -lhs) == min(2*period, 256*q**6)
                outcomes["period" if 2*period < 256*q**6 else "constant"] += 1
    assert len(outcomes) == 2
    print("Fourth-block valuation checks", dict(outcomes))


def small():
    # Eliminate v by completing the square in the first coordinate.
    trials = hits = 0
    examples = []
    for a in range(4, 9):
        x = 1 << a
        for w in range(2, isqrt(25*x)+1, 2):
            for u in range(-16*x, 16*x+1, 2):
                y = u*(1-3*w*w//4)+w**3
                if not y or y % 4:
                    continue
                for t in (-1, 1):
                    trials += 1
                    z2 = x**4+t*x**3+3*w**4//4+u*u-y*y
                    if z2 < 0 or isqrt(z2)**2 != z2:
                        continue
                    for z in {isqrt(z2), -isqrt(z2)}:
                        v, rem = divmod(2*z+3*w**4//4+u*u, x*x)
                        if not rem and abs(v) <= 239:
                            assert norm(x, v, w, u) == value(a, v, t)
                            hits += 1
                            if len(examples) < 5:
                                examples.append((a, v, t, w, u))
    print("Unrestricted small trials, hits, examples", trials, hits, examples)


def panel():
    assert 25*160**3+5*2**18+2**20*160 < 2**29
    assert 7*5**6+8*239*25+16 < 2**18
    assert 17*5**6+56*239*25+16 < 2**20
    for a in (540, 810, LOW, HIGH):
        d = threshold(a)
        assert 50*d >= 24*a+184 > 50*(d-1)
        print("a, threshold, free W bits, minimum initial exponent", a, d, a//2-d, (a+1)//2-12)
    assert 25*136**3+5*2**18+2**20*136 < 2**28
    assert 223*5**6+72*239*25+16 < 2**22
    assert 25*136*2**28+2**40 < 2**41
    reduced_bound = 1561*5**10+2288*239*5**6+3680*5**4+576*239**2*25+1280*239
    assert reduced_bound+136*2**28 < 2**36
    for a in range(LOW, HIGH+1):
        assert stronger(a) >= refined(a)
        assert 32*refined(a) >= 15*a+118 > 32*(refined(a)-1)
        assert (a+1)//2-12 >= threshold(a) >= stronger(a)
        assert 38*stronger(a) >= 18*a+133 > 38*(stronger(a)-1)
    for a in (LOW, HIGH):
        print("Stronger threshold, free bits", stronger(a), a//2-stronger(a))
        print("Refined threshold, free bits", refined(a), a//2-refined(a))
    print("Exponents covering the two curve families", HIGH-LOW+1)


if __name__ == "__main__":
    identity()
    synthetic()
    third_lifts()
    fourth_lifts()
    small()
    panel()
