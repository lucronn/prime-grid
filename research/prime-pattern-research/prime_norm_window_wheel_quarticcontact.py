"""Contact orders at odd-square coordinates and screened prime-column bounds."""

from fractions import Fraction
from math import isqrt

from flint import fmpz

from prime_norm_window_wheel_quarticprimecolumns import (
    convolution, dilate, primitive, split_powers, square_series,
)


def tripling(scale, limit):
    x = square_series(scale, limit)
    y = square_series(3*scale, limit)
    assert convolution(x, y, limit) == dilate(x ^ y, 4, limit)
    print("Tripling scale, series length, through", scale, len(x), limit)


def insert(basis, column):
    # Upper-triangular in increasing q order. The largest pivot gives
    # the longest nonzero contact in the entire span, over any field extension.
    while column:
        pivot = (column & -column).bit_length()-1
        if pivot not in basis:
            basis[pivot] = column
            return
        column ^= basis[pivot]
    raise AssertionError("dependent columns through the proved bound")


def spaces(scale, size):
    limit = 16*size**2+(1+scale)*size
    mask = (1 << (limit+1))-1
    powers = [1]
    for j in range(size):
        power = 0
        for i in square_series(scale, limit):
            power ^= powers[-1] << i
        powers.append(power & mask)
    closest = (0, 1, 0, 0)
    for d in range(size+1):
        pivots = {}
        for s in range(size+1):
            for i in range(d+1):
                insert(pivots, (powers[s] << i) & mask)
            upper = 16*d*s+d+scale*s
            order = max(pivots)
            assert len(pivots) == (d+1)*(s+1)
            assert len(pivots)-1 <= order <= upper
            if d*s == 0:
                assert order == upper
            elif order*closest[1] > upper*closest[0]:
                closest = (order, upper, d, s)
    print("Scale, spaces, largest-box order, upper, closest mixed test",
          scale, (size+1)**2, order, upper, closest)


def next_column(bound):
    n = bound+1+(17-bound-1) % 24
    while any(n % d == 0 for d in range(3, isqrt(n)+1, 2)):
        n += 24
    assert n % 24 == 17 and fmpz(n).is_prime()
    return n


def witness(n):
    jacobi = fmpz(3).jacobi(n)
    assert (jacobi == -1) == (n % 12 in (5, 7))
    return jacobi == -1


def columns(limit):
    marked = primitive(limit)
    assert marked == {n for n in split_powers(limit) if n % 8 == 1}
    for bound in (8, 32, 64):
        p = next_column(bound)
        screened = {n for n in marked if witness(n) and all(n % d for d in range(3, bound+1, 2))}
        col = {n for n in screened if n % p == 0}
        assert col ^ dilate(col, p*p, limit) == {p}
        primes = {n for n in screened if fmpz(n).is_prime()}
        assert {n for n in primes if n % p == 0} == {p}
        assert {p} ^ dilate({p}, p*p, p**3) ^ {p} == {p**3}
        print("Sieve, p, screened primitive marks, prime marks, column",
              bound, p, len(screened), len(primes), sorted(col))
    p = next_column(2**18)
    for j in range(1, 13):
        assert witness(p**j) == (j % 2 == 1)
    return p


def ceil_log(n):
    return (n-1).bit_length()


def size_bounds(p):
    # For r,s bounded by 2^u,2^v and b < 2^u, the contact is below 2^(u+v+5).
    assert p == 262193
    assert 10**1000 > 2**3321
    assert (99_999_999//1000)*3321 > 332_000_000
    # Use a short certified rational series for log_2(10) at the tight cutoff.

    def log_bounds(num, den):
        z = Fraction(num-den, num+den)
        lower = 2*sum(z**(2*i+1)/(2*i+1) for i in range(20))
        tail = 2*z**41/(41*(1-z**2))
        return lower, lower+tail

    lower, _ = log_bounds(5, 4)
    _, upper = log_bounds(2, 1)
    assert 99_999_999*(3+lower/upper) > 332_192_800
    # Use separate heights for the earlier small prime.
    degree = 16_609_638
    r = ceil_log(1500*155)+10*degree
    s = ceil_log(15000)+10*degree
    assert r+s+5 < 332_192_800
    print("Unsieved log degrees, contact exponent", degree, r, s, r+s+5)

    bits = ceil_log(p+1)
    # Refine the ceiling on the field exponent by powering a block of 1024.
    def field(n):
        full, rest = divmod(n, 1024)
        return full*ceil_log((p+1)**1024)+rest*bits

    for h, field_bits in ((290, field(2*p+2)), (298, field(2*p+2)), (316, 8*bits)):
        r = field_bits+2*p*h+ceil_log(p*(p*p+2))
        s = field_bits+2*p*h+ceil_log(2*p*(p+1)**2)
        assert min(r, s) >= 40 and p*p < 2**40
        contact = r+s+5
        assert contact < 332_000_000
        print("Odd column p, h, field, r, s, contact exponents", p, h, field_bits, r, s, contact)

    h = 600
    field_bits = field(p)
    r = field_bits+p*h+ceil_log(2*p)
    s = field_bits+p*h+ceil_log(p*(p+1))
    assert r+s+5 < 332_000_000
    print("Prime only p, h, field, r, s, contact exponents", p, h, field_bits, r, s, r+s+5)


if __name__ == "__main__":
    for scale in (1, 25, 289):
        tripling(scale, 262144)
        spaces(scale, 16)
    size_bounds(columns(262144))
