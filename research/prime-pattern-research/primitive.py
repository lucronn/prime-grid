"""Target certificates and exact polynomial checks for primitive.md."""

from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, product
from math import factorial, gcd, isqrt, prod

from order import series
from overlap import MAX_SURVIVORS, MIN_SURVIVORS, SIEVE, sieve_size
from probe import DAYS, EULER, HI, LO, M, YEAR
from structure import primes_through


def divisors(n):
    return sorted({d for j in range(1, isqrt(n)+1) if n % j == 0 for d in (j, n//j)})


@cache
def at_one(n):
    """Integer value and derivative via (X^n-1)/(X-1) and its proper factors."""
    value, derivative = n, n*(n-1)//2
    for d in divisors(n)[1:-1]:
        a, b = at_one(d)
        assert value % a == 0
        value //= a
        derivative -= value*b
        assert derivative % a == 0
        derivative //= a
    return value, derivative


def divide(a, b):
    quotient = 0
    while a.bit_length() >= b.bit_length():
        shift = a.bit_length() - b.bit_length()
        quotient ^= 1 << shift
        a ^= b << shift
    return quotient, a


def multiply(a, b):
    result = 0
    while b:
        term = b & -b
        result ^= a << (term.bit_length()-1)
        b -= term
    return result


def root_count(poly, d):
    """The modulus is squarefree for odd d, so the gcd degree counts roots."""
    a = (1 << d) + 1
    while poly:
        a, poly = poly, divide(a, poly)[1]
    return a.bit_length()-1


@cache
def phi(n):
    polynomial = (1 << n) + 1
    for d in divisors(n)[:-1]:
        polynomial, remainder = divide(polynomial, phi(d))
        assert not remainder
    return polynomial


def rotate(poly, shift, n):
    shift %= n
    return ((poly << shift) & ((1 << n)-1)) | (poly >> (n-shift))


def hasse(poly, index, n):
    value = 0
    while poly:
        term = poly & -poly
        exponent = term.bit_length()-1
        if exponent & index == index:
            value ^= 1 << ((exponent-index) % n)
        poly -= term
    return value


def algebra_controls():
    counts, exceptions = Counter(), []
    small_primes = set(primes_through(511))
    for n in range(3, 512, 2):
        p = phi(n)
        value, derivative = at_one(n)
        degree = sum(gcd(n, j) == 1 for j in range(n))
        support = [q for q in divisors(n) if q in small_primes]
        assert value == (support[0] if len(support) == 1 else 1)
        assert 2*derivative == degree*value
        assert degree == p.bit_length()-1 == root_count(p, n)
        assert all(root_count(p, d) == 0 for d in divisors(n)[:-1])
        assert (p & sum(1 << i for i in range(1, n, 2))).bit_count() % 2 == derivative % 2
        assert derivative % 2 == (len(support) == 1 and support[0] % 4 == 3)
        if n % 4 == 3 and n not in small_primes and derivative % 2:
            exceptions.append(n)
        counts["cyclotomic"] += 1
        if n <= 255:
            projector = 1
            for i in range(1, n):
                projector ^= rotate(projector, i, n)
                if i == n//2:
                    half = projector
            divisor = n // prod(support)
            assert projector == sum(1 << j for j in range(n) if gcd(j, n) == divisor)
            assert half == rotate(projector, -pow(16, -1, n), n)
            assert divide(projector, p)[1] == 1
            assert root_count(projector, n) == n-degree
            assert hasse(projector, 1, n).bit_count() % 2 == derivative % 2
            counts["projector"] += 1
        if n <= 63:
            for e in (1, 2, 3, 5, 8):
                common = 7
                for _ in range(e):
                    common ^= common << n
                for source in (1, p):
                    poly = multiply(common, source)
                    assert all(hasse(poly, j, n) == 0 for j in range(e))
                    leading = rotate(hasse(poly, e, n), e, n)
                    assert leading == divide(multiply(7, source), (1 << n)+1)[1] != 0
                    counts["normalizations"] += 1
    print(dict(counts), "exceptions on odd n=3 mod 4", exceptions)


def population_controls():
    for sign in (1, -1):
        counts = Counter()
        for m in range(4, 10):
            for k in range(2**(m-1)+1, 2**m, 2):
                n = (k << m) + sign
                prime = all(n % i for i in range(2, isqrt(n)+1))
                bit = at_one(n)[1] % 2
                assert bit == (prime and sign == -1)
                counts["inputs"] += 1
                counts["primes"] += prime
                counts["ones"] += bit
        print(f"sign {sign:+d}", dict(counts))


def dilation_controls():
    counts = Counter()
    for d, size in product(range(3, 26, 2), (2, 3, 4)):
        h = max(j for j in range(1, d) if j**(size-1) < d)
        for support in combinations(range(d), size):
            if any(gcd(a-b, d) != 1 for a, b in combinations(support, 2)):
                continue
            roots = root_count(sum(1 << i for i in support), d)
            for u in range(1, h**(size-1)+1):
                shifted = [(u*(j-support[0]) + d//2) % d - d//2 for j in support]
                if h*max(map(abs, shifted)) < d:
                    assert len(set(shifted)) == size
                    assert roots <= max(shifted)-min(shifted)
                    assert h*roots < 2*d
                    counts["supports"] += 1
                    counts["nonunit"] += gcd(u, d) > 1
                    counts["zeros"] += roots
                    break
            else:
                raise AssertionError((d, support))
    print("dilations", dict(counts))


def smooth_product(bits, scale):
    tilt = Q(scale, bits)
    z = scale * HI
    assert bits % 2 == 0 and tilt < Q(1, 6)
    correction = series(z, integrated=True) + Q(141, 100)*series(z)/(bits*LO) - tilt + Q(3, 1024)
    return EULER * bits * HI * series(correction)


def targets():
    terms = (M-1)//41 + 1
    assert 72*(terms-1) < 2*M-1 and 2*M+1 < 2**29
    print("primitive factor terms", terms)
    bits = 6_000_000
    tilt = Q(4, bits)
    sigma = smooth_product(bits, Q(4))
    # Round the exponent in 2^(-tilt * (m-2-bits)) toward zero.
    power = int(tilt * (M-2-bits))
    smooth = 2*sigma/2**power
    assert smooth < Q(1, 2**72)
    print("prime-power terms", bits//42 + 1, "Euler upper", float(sigma),
          "smooth probability bound", float(smooth))
    bits = 8_200_000
    scale = Q(13, 2)
    sigma = smooth_product(bits, scale)
    assert (41 + 1/(LO*2**41)) * 199_999 < bits
    # Tighten the endpoint bound and omit the even Euler factor.
    assert Q(14143, 10000)**2 > 2
    exponent = scale*(M-2)/bits
    residual = (exponent-int(exponent))*LO
    lower = 2**int(exponent)*sum(residual**j / factorial(j) for j in range(12))
    smooth = (64*Q(14143, 10000)+1)*sigma / (2*lower)
    assert smooth < Q(1, 2**65)
    print("200000 terms: Euler upper", float(sigma), "smooth probability bound", float(smooth))
    upper = (YEAR-75-2*DAYS)*86400 / MAX_SURVIVORS
    p = Q(178, 100)*SIEVE/(2*M)
    x = MIN_SURVIVORS*p
    chance = 1 - 1/sum(x**j/factorial(j) for j in range(12)) - sieve_size()
    print("cost cap seconds, conditional success floor", float(upper), float(chance))


if __name__ == "__main__":
    targets()
    algebra_controls()
    population_controls()
    dilation_controls()
