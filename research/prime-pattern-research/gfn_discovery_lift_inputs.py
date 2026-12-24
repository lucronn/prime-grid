"""Certify lost information in once-rounded binary32 inputs to the real lift."""

from fractions import Fraction as F
from math import prod
from struct import pack

from gfn_discovery_ordinary import plan as second
from gfn_discovery_parity_grid import HIGH, LOW, N, PRIMES, T, VARIABLE
from gfn_dither import square, value
from structure import primes_through, strong_prime_check


FIXED = PRIMES[:6]
DROPPED = FIXED[-1]
PREVIOUS_ERROR = F(5, 2**53)


def generator(q, n):
    """Factor only the small quotient of q-1 by the power-of-two length."""
    assert strong_prime_check(q) and q % (2*n) == 1 and n & (n-1) == 0
    length = (q-1)//n
    primes = [p for p in primes_through(length) if length % p == 0]
    return next(g for g in range(2, q) if all(pow(g, (q-1)//p, q) != 1 for p in primes))


def legendre(x, q):
    y = pow(x, (q-1)//2, q)
    return -1 if y == q-1 else y


def constant(q, n, g):
    step = pow(g, n, q)
    length = (q-1)//n
    z = 1
    total = 0
    for j in range(length):
        total += (-1 if j & 1 else 1)*legendre(1-z, q)
        z = z*step % q
    assert z == 1 and total % 2
    return total


def pack32(x):
    return pack(">f", float(x))


def rounding_cell(center):
    """Exact radius to the nearer binary32 boundary inside the binade."""
    assert 0 < center < 1
    exponent = center.numerator.bit_length()-center.denominator.bit_length()
    if center < F(2)**exponent:
        exponent -= 1
    assert -126 <= exponent < 0
    scale = 1 << (23-exponent)
    rounded = round(center*scale)
    assert 2**23 < rounded < 2**24
    return F(1, 2*scale)-abs(center-F(rounded, scale))


def certificate(q, d, divisor, dropped, radix_floor, factor):
    """Use the exact radix or a uniform lower bound for all admissible radices."""
    assert q in VARIABLE and divisor in FIXED and dropped in FIXED and divisor != dropped
    g = generator(q, N)
    m = (q-1)//N
    first = constant(q, N, g)
    alpha = F(divisor, d*q)
    beta = F(factor*T, dropped*divisor*radix_floor)
    assert m*(alpha+beta) < F(99, 100)
    energy = q*(alpha+beta)**2
    assert energy < min(F(26*N, 100), F(995*5450, 1000))
    assert 12*factor*d*(T//dropped) < radix_floor**2
    # All nonconstant Jacobi coefficients are even. Include both signs.
    margins = []
    magnitudes = (abs(first), *range(2, m+1, 2))
    for magnitude in magnitudes:
        z, offset = magnitude*alpha, magnitude*beta
        gap = rounding_cell(z)
        assert gap > offset+PREVIOUS_ERROR
        margins.append((gap/offset, magnitude))
        for sign in (-1, 1):
            lo, hi = sign*z-offset, sign*z+offset
            assert pack32(lo) == pack32(hi) == pack32(sign*z)
            assert float(lo) != float(hi)
    ratio, closest = min(margins)
    print("d, q, g, A0, exchanged, dropped, scale, magnitudes, tightest, ratio, peak, energy",
          d, q, g, first, divisor, dropped, factor, len(magnitudes), closest,
          float(ratio), float(m*(alpha+beta)), float(energy))
    return ratio


def physical():
    plan = second()
    q = 985_661_441
    r = FIXED[0]
    assert plan.d == 538 and plan.s % q == 0 and plan.t == T
    assert plan.s*T >= 5450*plan.radix**2
    a, b = plan.s//q*r, T//(DROPPED*r)
    assert a*b*q == plan.s*(T//DROPPED)
    assert a % 2 == b % 2 == 1
    assert (4*a*b*q) % DROPPED and (4*a*b*q) % (plan.s*(T//DROPPED)) == 0
    assert 12*plan.d**2*a*b*q < plan.radix**3
    print("Public scales a, b and raw separation in radix-square units",
          a, b, float(F(4*a*b*q, plan.radix**2)))
    # The smallest omitted p maximizes b when r is fixed.
    assert min(FIXED[1:]) == DROPPED and len(FIXED) == 6
    assert certificate(q, plan.d, r, DROPPED, plan.radix, 1) > F(115, 100)
    return a, b, plan.radix


def envelope():
    q, d = 998_244_353, 548
    # A nonempty parameter envelope, independent of the candidate screen.
    s = prod(VARIABLE[11:16])
    assert s % q == 0 and LOW <= d*s <= HIGH and s*T >= 5450*(d*s)**2
    for p in FIXED:
        r = FIXED[4] if p != FIXED[4] else FIXED[2]
        for factor in ((1, 4, 6) if r == FIXED[4] else (1,)):
            assert (4*factor*s*(T//p)) % p
            ratio = certificate(q, d, r, p, LOW, factor)
            assert ratio > F(103, 100)


def jacobi(q, n, g):
    """Direct short construction by the character definition."""
    coeffs = [0]*n
    z = 1
    for j in range(q-1):
        sign = -1 if (j//n) & 1 else 1
        coeffs[j % n] += sign*legendre(1-z, q)
        z = z*g % q
    assert z == 1 and coeffs[0] == constant(q, n, g)
    assert max(map(abs, coeffs)) <= (q-1)//n
    assert all(x % 2 == 0 for x in coeffs[1:])
    return coeffs


def controls(a, b, radix):
    rows = changed = 0
    for q, n in ((17, 8), (41, 4), (97, 16), (193, 32), (257, 64), (769, 128)):
        poly = jacobi(q, n, generator(q, n))
        conjugate = [poly[0]] + [-x for x in reversed(poly[1:])]
        assert conjugate == [(-1 if i & 1 else 1)*x for i, x in enumerate(poly)]
        plus = [a*x+b*y for x, y in zip(poly, conjugate, strict=True)]
        minus = [a*x-b*y for x, y in zip(poly, conjugate, strict=True)]
        assert [x % 2 for x in plus] == [x % 2 for x in minus]
        assert all(pack32(F(x, radix)) == pack32(F(y, radix))
                   for x, y in zip(plus, minus, strict=True))
        retained = a*b*q
        first, second_square = square(plus), square(minus)
        delta = [x-y for x, y in zip(first, second_square, strict=True)]
        assert delta == [4*retained]+[0]*(n-1)
        assert [v % retained for v in first] == [v % retained for v in second_square]
        assert delta[0] % DROPPED
        modulus = radix**n+1
        assert (value(plus, radix)**2-value(minus, radix)**2) % modulus == 4*retained
        # Replacing conjugation with the original signs destroys the identity.
        bad = [4*a*b*z for z in square(poly)]
        assert bad != delta
        changed += sum(x != y for x, y in zip(bad, delta, strict=True))
        rows += n
    print("Short signed square positions, wrong-sign changes", rows, changed)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    controls(*physical())
    envelope()
