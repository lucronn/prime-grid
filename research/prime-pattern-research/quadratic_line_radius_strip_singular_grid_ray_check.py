"""Independent 16,384-wheel check by Euler powers and row reduction."""

from fractions import Fraction
from math import ceil, isqrt, prod

import numpy as np


LIMIT = 16_384
Y = 2**25
L = 332_192_807


def primes():
    sieve = bytearray([1])*(LIMIT+1)
    for p in range(2, isqrt(LIMIT)+1):
        if sieve[p]:
            for index in range(p*p, LIMIT+1, p):
                sieve[index] = 0
    return [p for p in range(2, LIMIT+1) if sieve[p]]


def prime_by_division(q, divisors):
    assert 1 < q < LIMIT**2
    for p in divisors:
        if p*p > q:
            return True
        if q % p == 0:
            return False
    return True


def multiply(left, right):
    # In the integral basis 1, r, with r^2 = r - 8.
    x, y = left
    u, v = right
    return x*u-8*y*v, x*v+y*u+y*v


def norm(pair):
    x, y = pair
    return x*x+x*y+8*y*y


def ray_bit(generator, q):
    value = sum(generator) % 8
    assert value % 2
    return ((value*value-1)//8+(q-1)//2) % 2


def candidates(count, divisors):
    table = {}
    u = 4097
    while len(table) < count:
        for v in range(1, 128, 2):
            q = ((4*u+v)**2+31*v*v)//8
            if q <= Y or q in table or not prime_by_division(q, divisors):
                continue
            # lambda = 2u+v*conjugate(r) and beta = lambda^3*r/8.
            lam = 2*u+v, -v
            assert norm(lam) == 2*q
            cube = multiply(multiply(lam, lam), lam)
            a, b = multiply(cube, (0, 1))
            assert a % 8 == b % 8 == 0
            beta = a//8, b//8
            assert norm(beta) == q**3
            table[q] = beta
            if len(table) == count:
                break
        u += 2
    return list(table.items())


def equations(wheel, stock):
    numbers = np.array([q for q, _ in stock], dtype=np.uint32)
    rhs = 1 << len(stock)
    rows = [rhs | 1, rhs | 2]
    for p in wheel:
        # Repeated squaring works directly on the candidates. No residue table.
        bases = numbers % p
        powers = bases.copy()
        for digit in bin((p-1)//2)[3:]:
            powers = powers*powers % p
            if digit == "1":
                powers = powers*bases % p
        assert np.all((powers == 1) | (powers == p-1))
        vector = int.from_bytes(np.packbits(powers != 1, bitorder="little"), "little")
        if p != 3 and p % 8 in (1, 7):
            vector |= rhs
        rows.append(vector)
    rows.append(sum(ray_bit(beta, q) << i for i, (q, beta) in enumerate(stock)))
    return rows


def lexicographic_basis_solution(rows, size):
    # Eliminate equations from their lowest column up and set free bits to zero.
    pivots = [0]*size
    for original in rows:
        row = original
        while row:
            bit = (row & -row).bit_length()-1
            assert bit < size
            if not pivots[bit]:
                pivots[bit] = row
                break
            row ^= pivots[bit]
        assert row
    used = max(i for i, row in enumerate(pivots) if row)+1
    result = 1 << size
    for i in reversed(range(used)):
        if (pivots[i] & result).bit_count() % 2:
            result |= 1 << i
    assert all((row & result).bit_count() % 2 == 0 for row in rows)
    assert result & 3 == 3
    return result ^ (1 << size), used


def jacobi(value, p):
    sign = 1
    value %= p
    while value:
        while value % 2 == 0:
            if p % 8 in (3, 5):
                sign = -sign
            value //= 2
        if p % 4 == value % 4 == 3:
            sign = -sign
        value, p = p % value, value
    return sign if p == 1 else 0


def logarithm(d):
    # -log(1-1/d) and a geometric upper bound on its tail.
    low = sum(Fraction(1, i*d**i) for i in range(1, 65))
    return low, low+Fraction(1, 65*(d-1)*d**64)


def height(bits):
    low2, high2 = logarithm(2)
    small, large = logarithm(32)
    low, high = 5-large/low2, 5-small/high2
    j = ceil(Fraction(L-1-bits, 2)/low)
    assert bits+2+2*(j-1)*high < L+1
    floor = bits+2+2*j*low-L
    ceiling = bits+3+2*j*high-L
    assert 1 < floor < ceiling < 12
    return j, float(floor), float(ceiling)


def check():
    divisors = primes()
    wheel = [p for p in divisors if p not in (2, 31)]
    stock = candidates(len(wheel)+67, divisors)
    rows = equations(wheel, stock)
    mask, used = lexicographic_basis_solution(rows, len(stock))
    chosen = [entry for i, entry in enumerate(stock) if mask >> i & 1]
    b = prod(q for q, _ in chosen)
    generator = (1, 0)
    for _, beta in chosen:
        generator = multiply(generator, beta)
    assert norm(generator) == b**3
    assert b % 3 == 1 and b % 31 and ray_bit(generator, b) == 0
    assert jacobi(8*b, 31) == 1
    negatives = sum(jacobi(8*b, p) == -1 for p in wheel if p != 3)
    assert negatives == len(wheel)-1
    j, low, high = height(b.bit_length())
    print("limit, dimension, used, selected, bits, height, residue",
          LIMIT, len(wheel)+1, used, len(chosen), b.bit_length(), j, b % 10**12)
    print("negative symbols, ray bit, b mod 3 and 31, log2(A/X) bounds",
          negatives, ray_bit(generator, b), b % 3, b % 31, low, high)


if __name__ == "__main__":
    check()
