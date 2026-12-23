"""Reduced checks for the repeated base-four Euler sections and finite bounds."""

from fractions import Fraction
from math import isqrt, prod

from primitive import multiply
from quadratic_line_radius_strip_primitive_hecke import euler_product
from quadratic_line_radius_strip_projection_bound import rank
from quadratic_line_radius_strip_singular_euler_section import triangle_shifts


HEIGHT = 55_365_471
BASE = 967
NEGATIVE = ((1, 5), (2, 17), (4, 257), (8, 65537), (16, 641))
POSITIVE = ((5, 11), (11, 23), (11, 89), (23, 47), (89, 179),
            (17, 43691), (34, 137), (32, 6700417))
QUOTIENTS = ((1, 257, 11), (2, 257, 11), (1, 65537, 11), (4, 641, 19))


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n)+1))


def raw(start, depth):
    stop = start+64
    bits = euler_product(4**depth*stop-1, (1, 2, 4))
    rows = []
    columns = [0]*64
    for j in range(depth+1):
        step = 4**j
        row = 0
        for i, v in enumerate(range(start, stop)):
            address = step*v+(step-1)//3
            label = 8*step*(3*v+1)-1
            assert label == 24*address+7
            bit = (bits >> address) & 1
            count = sum(label % d == 0 for d in range(1, isqrt(label)+1))
            assert bit == count % 2
            row |= bit << i
            columns[i] |= bit << j
        rows.append(row)
    assert rank(rows) == len(rows)
    singletons = sum(1 << j in columns for j in range(depth+1))
    print("raw start, labels, rank, singleton types, zeros",
          start, 64*len(rows), len(rows), singletons, columns.count(0))


def local_checks():
    assert prime(BASE) and BASE % 24 == 7
    cases = []
    for m, p in NEGATIVE:
        assert prime(p) and p % 4 == 1
        assert pow(4, m, p) == p-1 and pow(4, m, p*p) != p*p-1
        root = next(i for i in range(p) if (BASE*i*i+2) % p == 0)
        correction = -(BASE*root*root+2)//p * pow(2*BASE*root, -1, p)
        root = (root+p*correction) % (p*p)
        assert (BASE*root*root+2) % (p*p) == 0
        assert pow(4, m*p, p*p) == p*p-1
        cases.append((m, p, -1))
    for m, p in POSITIVE:
        assert prime(p) and p % 24 != 7
        assert pow(4, m, p) == 1 and pow(4, m, p*p) != 1
        cases.append((m, p, 1))
    for t, p, r in QUOTIENTS:
        ell = 4**t+1
        assert prime(ell) and prime(p) and prime(r) and ell != p
        assert (pow(4, t*p, ell*ell)+1) % (ell*ell) != 0
        residue = (pow(4, t*p, r)+1)*pow(ell, -1, r) % r
        assert pow(residue, (r-1)//2, r) == r-1
    checks = exceptions = 0
    for d in range(1, 10_001):
        covered = False
        for m, p, sign in cases:
            if d % m or (d//m) % p == 0 or (sign == -1 and d//m % 2 == 0):
                continue
            for exponent in (d, -d):
                residue = (sign*pow(4, exponent, p*p)-1) % (p*p)
                assert residue and residue % p == 0
                checks += 1
            covered = True
        if not covered:
            assert any(d % (2*t*p) == 0 for t, p, _ in QUOTIENTS)
            exceptions += 1
    print("signed valuation checks, distances needing quotient", checks, exceptions)


def production():
    assert 3+2*HEIGHT == 110_730_945
    assert 5*11*23*89*47*179 > HEIGHT
    assert 2*17*43691*137 > HEIGHT
    assert 4*257*(4*257+1)*(8*257+1) > HEIGHT
    assert 8*65537*(4*65537+1) > HEIGHT
    assert 16*641*(16*641+1) > HEIGHT
    assert 32*6700417 > HEIGHT
    modulus = 3*BASE**2*prod(p*p for _, p in NEGATIVE)*prod(p for _, p in POSITIVE)
    bits = modulus.bit_length()+sum(2*t*p+1 for t, p, _ in QUOTIENTS)
    assert bits < 140_000 < 166_250_000-1-6-166_096_416
    assert 332_192_830-110_730_945-3 > 221_000_000
    normalized = Fraction(3, 8)*(Fraction(1, 8)+Fraction(1, 50))
    assert normalized < Fraction(55, 1000) < Fraction(2*7_460_379-1, 2**28)
    print("extra CRT bits, normalized order ratio", bits, normalized)


def normalized(depth, aligned):
    D = 8*4**depth
    limit = 55*D**3//1000
    length = (limit-21)//24+1
    mask = (1 << length)-1
    degree = D**2//50
    # Clear three copies of each normalizing denominator.
    terms = [1]
    for j in range(1, depth+1):
        dilation = 4**(depth-j) if aligned else 1
        unit = euler_product(length-1, (dilation, 2*dilation, 4*dilation))
        orbit = 4**j
        first = dilation*((orbit-1)//3)
        keep = sum(1 << i for i in range(first, length, dilation*orbit))
        source = unit & keep
        powers = []
        for exponent in range(4):
            term = 1
            for i in range(3):
                term = multiply(term, source if i < exponent else unit) & mask
            powers.append(term)
        terms = [multiply(term, factor) & mask for term in terms for factor in powers]
    # One residue group of powers of Y suffices after removing a common unit.
    step = sum(1 << (1+s) for s in triangle_shifts(length-1, 8))
    columns = []
    for series in terms:
        for _ in range(degree//8+1):
            columns.append(series)
            series = multiply(series, step) & mask
    assert rank(columns) == len(columns)
    print("normalized depth, aligned, compressed rank, total rank",
          depth, aligned, len(columns), len(terms)*(degree+1))


if __name__ == "__main__":
    production()
    local_checks()
    raw(0, 5)
    raw(64, 6)
    normalized(1, False)
    normalized(2, False)
    normalized(2, True)
