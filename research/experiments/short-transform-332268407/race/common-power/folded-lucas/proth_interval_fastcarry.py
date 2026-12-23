"""A single nonzero index trit for the deterministic interval screen."""

from math import gcd, lcm

from flint import arb, ctx, fmpz

from proth_binary_interval import LIMIT, POWER, offset
from proth_interval_kummer import binomial, decode, weight


PERIOD = 209_590_549
SCALE = 2**316


def parameters():
    assert PERIOD == 7*2137*14011 and 14011 < LIMIT
    assert POWER > 316 and SCALE > 4*3**122
    # D/(dY), bounded using the complete binary width interval for Y.
    ratio = arb(PERIOD)*arb(3).log()/arb(2).log() - 316
    assert arb(2)**(ratio-332192842) > 6
    assert arb(2)**(ratio-332192841) < 13
    assert 15*(1 + arb(LIMIT)/2**100)/6 < 3
    assert 15*(1-arb(1)/2**100)/13 > arb(11)/10
    for r in (47, 62):
        old = 209_590_347 + 3*r - 3
        print("Precision, old and new top trits, ratio", r, old, 2*r-1, old/(2*r-1))


def top(u, v, e, r):
    """Top argument modulo 3^(2r−1) after cancelling the low factorial blocks."""
    assert 0 < u < v and gcd(v, 3) == 1
    exponent = e - 2*r + 2
    assert exponent > v.bit_length()
    h = -u*pow(3, -exponent, v) % v
    precision = 3**(2*r-1)
    return -h*pow(v, -1, precision) % precision


def literal(u, v, index, r):
    """Independent rational product, cancelling powers of three term by term."""
    modulus = 3**r
    numerator = denominator = 1
    order = 0
    for j in range(index):
        a, b = u-j*v, v*(j+1)
        while a % 3 == 0:
            a //= 3
            order += 1
        while b % 3 == 0:
            b //= 3
            order -= 1
        numerator = numerator*a % modulus
        denominator = denominator*b % modulus
    assert order >= 0
    return 3**order*numerator*pow(denominator, -1, modulus) % modulus


def literal_checks():
    tests = [(5, 5, 26, 1), (5, 6, 16, 1), (5, 8, 728, 2),
             (7, 9, 2810, 2), (5, 10, 1312, 3), (5, 11, 19682, 3)]
    for n, e, d, r in tests:
        block = 3**e
        size = d*n
        denominator = block-1
        z = 3*(block//(3*size)+1)
        assert block % d == (2*n-1) % d and gcd(d, 3*n) == 1
        assert d > 4*3**(2*r-2) and block > (2*n-1)*3**(2*r-2)
        assert block < z*size < 3*block
        index = 3**(e-r+1)
        first = literal(2*n-1, size, index, r)
        second = literal((2*n-1)*denominator - z*size, size*denominator, index, r)
        assert (second-first) % 3**r == ((block+1) % n == 0)
    print("Literal differences", len(tests))


def scaled():
    labels = range(8)
    y = lcm(*(offset(i) for i in labels))**2 << 783
    e = y//2
    period = 736
    denominator = 3**period - 1
    assert e % period == 0 and pow(3, e, SCALE) == 1
    for r in (47, 62):
        total = 0
        for i in labels:
            a = offset(i)
            n = 1 + y//a
            z = 6*a
            size = SCALE*n
            assert n % SCALE == 1 and 3*denominator < 2*z*size < 5*denominator
            first = top(2*n-1, size, e, r)
            second = top((2*n-1)*denominator-z*size, size*denominator, e, r)
            prime = bool(fmpz(n).is_prime())
            assert prime == (pow(3, (n-1)//2, n) == n-1)
            assert (second-first) % 3**(2*r-1) == int(prime)
            index = 3**(r-1)
            result = (binomial(second, index, r) - binomial(first, index, r)) % 3**r
            assert result == int(prime)
            total += result*weight(i, r)
        assert decode(total, 1, r) == (2, [0, 3])
        print("Scaled Y bits, precision, residue, labels", y.bit_length(), r, total, [0, 3])


if __name__ == "__main__":
    ctx.prec = 128
    ctx.threads = 1
    parameters()
    literal_checks()
    scaled()
