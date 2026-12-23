"""CRT tests for finite dyadic minors of two ordinary coefficient sequences."""

from fractions import Fraction
from math import gcd, prod

from cubic_orientation import crt
from dyadic import N_BITS
from smooth_check import order
from structure import primes_through


TERNARY = (17, 953, 354689)
BINARY = (7, 127, 337, 2287)


def binary_root(c, degree, target, bits):
    """Solve c*x^degree = target modulo 2^bits for degree two or six."""
    x = 1
    assert (c-target) % 8 == 0
    for j in range(3, bits):
        if ((c*x**degree-target) >> j) & 1:
            x += 1 << (j-1)
    assert (c*x**degree-target) % (1 << bits) == 0
    return x


def local_root(c, degree, bit, p):
    target = c*(2*bit-1)+p
    root = next(x for x in range(1, p) if (c*x**degree-target) % p == 0)
    correction = (target-c*root**degree)//p
    derivative = c*degree*root**(degree-1)
    x = root+p*(correction*pow(derivative, -1, p) % p)
    assert (c*x**degree-target) % (p*p) == 0
    return x


def crossed(c, degree, primes):
    # Four local labels generate a 16 x 16 certificate, without factoring the diagonals.
    length = 8
    square = prod(primes)**2
    bits = length+4+square.bit_length()
    step = 1 << bits
    rows = []
    for mask in range(1 << len(primes)):
        r = crt(2**length-1, 2**length, c % 9, 9)
        modulus = 9*2**length
        w, period = 1, 9*c
        for i, p in enumerate(primes):
            bit = (mask >> i) & 1
            r = crt(r, modulus, c*bit, p*p)
            modulus *= p*p
            w = crt(w, period, local_root(c, degree, bit, p), p*p)
            period *= p*p
        assert 0 < r < step
        w = crt(w, period, binary_root(c, degree, r, bits), step)
        n = c*w**degree
        assert n % step == r and w % (9*c) == 1 and w < step*period
        rows.append((n-r, r))
    differences = 0
    for i, (upper, r) in enumerate(rows):
        for j, (_, low) in enumerate(rows):
            n = upper+low
            assert (n+1) % 2**length == 0 and n % 9 == c % 9
            if degree == 6:
                assert (n-2)//3 == (upper//(3*step))*step+(low-2)//3
            else:
                assert n//8 == (upper//step)*(step//8)+low//8
            for k, p in enumerate(primes):
                if (i ^ j) >> k & 1:
                    assert n % (p*p) == p
                    differences += 1
            assert (r == low) == (i == j)
    print("cross grid c, entries, local differences", c, len(rows)**2, differences)


def determinant_risk(size, bits):
    # σ₁(n) < 2^(bits+29), then use the Leibniz bound and the 64-bit prime band.
    assert bits <= N_BITS < 2**29-1
    return Fraction(size*(bits+29+size.bit_length()), 2**63)


def sizes(primes):
    for c, degree, length, labels in ((23, 6, 55_000_000, 4096),
                                      (407, 2, 55_000_000, 26), (407, 2, 8, 36)):
        assert len(primes) >= labels and all(gcd(p, 6*c) == 1 for p in primes[:labels])
        square_bits = 2*labels*primes[labels-1].bit_length()
        bits = length+4+square_bits
        w_bits = (9*c).bit_length()+square_bits+bits
        # One spare bit covers changing the low residue in a crossed entry.
        height = c.bit_length()+degree*w_bits+1
        assert height < N_BITS
        print("degree, suffix, log2 rank, last p, bits, crossed height",
              degree, length, labels, primes[labels-1], bits, height)
        if degree == 2:
            risk = determinant_risk(2**labels, height)
            assert risk < Fraction(1, 100)
            print("64-bit minor risk", float(risk))


def repeated(cascade, degree, stride, offset, odd, count):
    forced = stride
    primes = primes_through(354689)
    for p in cascade:
        assert p in primes and forced % order(2, p, p-1) == 0
        assert pow(2, forced, p*p) != 1
        assert gcd(forced, p) == 1
        if degree == 6:
            assert p % 9 == 8
        else:
            assert p % 16 == 15 or p % 8 == 1 or p == 7
        forced *= p
    modulus = prod(cascade)
    overhead = 5+degree*((odd*modulus).bit_length()+offset)
    height = stride*degree*count+overhead
    assert height <= N_BITS and stride*count < forced
    for i in range(1, 17):
        bits = stride*i+offset
        x = binary_root(23, degree, -1, bits)
        w = crt(crt(0, modulus, 1, odd), modulus*odd, x, 1 << bits)
        k, rem = divmod(23*w**degree+1, 1 << bits)
        assert rem == 0 and k % 9 in (3, 6)
        for j in range(1, 17):
            n = k*(1 << (stride*j+offset))-1
            assert n % 9 in (2, 5) and n % 16 == 15
            if i != j:
                assert any(n % p == 0 and n % (p*p) for p in cascade)
    print("repeated sections, degree, rows, checked, height", degree, count, 256, height)
    if degree == 2:
        # Pull the row and column powers out before applying Hadamard.
        bits = stride*(count+1)+overhead+29+(count.bit_length()+1)//2
        print("64-bit repeated minor risk", float(Fraction(count*bits, 2**63)))


if __name__ == "__main__":
    primes = [p for p in primes_through(2**21) if p % 72 == 17]
    for c, degree in ((23, 6), (407, 2)):
        crossed(c, degree, primes[:4])
    sizes(primes)
    repeated(TERNARY, 6, 8, 0, 3, 6_920_679)
    repeated(BINARY, 2, 3, 1, 207, 55_365_000)

