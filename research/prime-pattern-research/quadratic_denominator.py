"""Recover the exact four-square shells from one ternary shell per odd denominator."""

from collections import Counter
from fractions import Fraction as Q
from math import gcd, isqrt, pi, sqrt
from time import process_time

from class_jump_check import bezout
from quadratic_fraction import center, centered_point, four_squares, mul, rotate
from quadratic_gaussian import bilinear
from quadratic_neighbors import star, two_squares
from quadratic_reverse import norm
from quadratic_single_bounds import B, M, N
from quadratic_theta_block import theta


def ternary_norm(t, a, u):
    coefficient = (a-1)//2+t*t//8
    real = center(t//2+coefficient*u, t*t//2)
    value, rem = divmod(a*u*(t-u)-real*real, t*t)
    assert rem == 0
    return real, value


def legendre(value):
    if value <= 0:
        return value == 0
    while value % 4 == 0:
        value //= 4
    return value % 8 != 7


def ternary_points(rows, value):
    if value < 0:
        return
    for z in range(-isqrt(value), isqrt(value)+1):
        for x, y in rows.get(value-z*z, ()):
            yield x, y, z


def eta_of(point, t):
    for u in range(1, t//2, 2):
        numerator = centered_point(point, (1+t//2)*u, t)
        if norm(numerator) == u*(t-u):
            return u, mul(point, star(numerator))
    raise AssertionError("missing denominator")


def signed_lift(x, parity, modulus):
    x %= modulus
    return x if x % 2 == parity else x-modulus


def recover_label(eta, a, z, counts):
    # Synthesize a vector with sum of the outer coordinates one modulo a.
    g, vec = a, (0, 0, 0)
    for axis in ((0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)):
        row = rotate(star(eta), axis)[1:]
        g, left, right = bezout(g, row[0]+row[2])
        vec = tuple((left*x+right*y) % a for x, y in zip(vec, row))
        counts["Bezout steps"] += 1
        if g == 1:
            break
    assert g == 1
    x = signed_lift(2*z*vec[1], 1, a)
    y = signed_lift(z*(vec[0]-vec[2]), 0, a)
    assert x*x+2*y*y == a*a-2*z*z
    return abs(x), abs(y)//2


def shell_checks():
    counts = Counter()
    for t in (8, 16, 32, 64):
        rows = two_squares(t*t//4)
        for a in range(2*t-1, t*t//4, 2*t):
            actual = Counter()
            expected = Counter()
            for point in four_squares(rows, a):
                if point[0] % 4 != 1 or point[2] % 4 != 2:
                    continue
                u, eta = eta_of(point, t)
                actual[u, eta] += 1
                z = bilinear(point)
                if z % 8 or gcd(a, z) != 1:
                    continue
                if gcd(a, *eta) > 1:
                    counts["content labels"] += 1
                    continue
                pair = recover_label(eta, a, z, counts)
                assert pair in theta(a*a-2*z*z)
                w = rotate(star(point), (0, 0, 1, 0))
                assert pair == (abs(w[2]), abs(w[1]-w[3])//4)
                counts["recovered labels"] += 1
            for u in range(1, t//2, 2):
                real, value = ternary_norm(t, a, u)
                occupied = False
                for triple in ternary_points(rows, value):
                    eta = (real,)+tuple(t*j for j in triple)
                    common = gcd(a, u*(t-u), *eta)
                    expected[u, eta] = sum(d for d in range(1, common+1) if common % d == 0)
                    occupied = True
                    counts["content branches"] += common > 1
                assert occupied == legendre(value)
                counts["denominators"] += 1
                counts["occupied"] += occupied
            assert expected == actual
            counts["norms"] += 1
            counts["ternary points"] += len(actual)
            counts["unit orbits"] += sum(actual.values())
    for point in ((-7, -1, 2, 3), (1, -5, -6, -1)):
        assert norm(point) == 63 and bilinear(point) == 32
        assert eta_of(point, 16) == (7, (-63, 0, 0, 0))
    print("Ternary replay", dict(counts))


def progression_checks():
    counts = Counter()
    for exponent in range(9, 17):
        t = 2**exponent
        # P divides T/2, P' at least eight. The last coefficient has a short period.
        for p, delta in ((64, 1), (128, 4), (256, 2)):
            alpha = 3*p//16+delta
            a = t*t//p*alpha-1
            j = t*t//(2*p)
            k = alpha+p//4
            period = p//gcd(p, k)
            occupied = positive = 0
            length = t//(2*period)
            for first in range(1, period, 2):
                ell = center(k*first, p)
                seen = set()
                signs = []
                for u in range(first, t//2, period):
                    real, value = ternary_norm(t, a, u)
                    assert real == t//2-u+j*ell
                    n = (k*u-ell)//p
                    expanded = ((u*u-1)//4-u*n+(t//2)*n
                                +(t*alpha//(2*p)-t//8)*u-t*t//(4*p*p)*ell*ell)
                    assert value == expanded
                    seen.add(value % length)
                    signs.append(value >= 0)
                    occupied += legendre(value)
                    positive += value >= 0
                    counts["denominators"] += 1
                assert len(seen) == length
                hits = [i for i, flag in enumerate(signs) if flag]
                assert not hits or hits[-1]-hits[0]+1 == len(hits)
                counts["progressions"] += 1
            assert abs(positive/(t//4)-pi*sqrt(a)/(2*t)) <= 2/period+2*period/t
            assert abs(occupied-5*positive/6) <= exponent*period//2+1
            if exponent == 16:
                print("T, P', archimedean, occupied, continuous",
                      t, period, positive, occupied, 5*pi*sqrt(a)/(12*t))
    print("Progression replay", dict(counts))


def target_bounds():
    log_t = N//2+1
    log_p = 2*log_t-M
    assert log_p == 55_365_474
    assert log_t-1-log_p == 27_682_737
    assert log_t < 2**27
    # The dyadic exclusion tail and progression endpoints are below this margin.
    assert 27_682_737-27 > 27_682_709
    discrepancy = Q(5, 6)*(Q(2, 2**32)+Q(1, 2**100))+Q(1, 2**90)
    assert discrepancy < Q(3881, 10**13)
    # The reciprocal-sum certificate in quadratic_fiber.md applies to every rough A.
    reciprocal = Q(86_219_609, 10**9)
    branch = 2*reciprocal*(Q(1, B)+Q(2, 2**32)+Q(1, 2**100))+Q(1, 2**90)
    assert branch < Q(522, 10**11)
    base = 5*pi*sqrt(3)/48
    print("Density center, finite discrepancy, branch cap",
          base, float(discrepancy), float(branch))


if __name__ == "__main__":
    for check in (shell_checks, progression_checks, target_bounds):
        start = process_time()
        check()
        print(check.__name__, "CPU", process_time()-start)

