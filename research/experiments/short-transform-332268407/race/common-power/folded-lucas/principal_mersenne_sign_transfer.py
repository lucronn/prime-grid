"""Exact cyclic carry transfer, uniform cancellation and a mask rank check."""

from math import comb, factorial, gcd
from time import process_time

import numpy as np
from flint import fmpz, fmpz_mat, fmpz_mod_ctx, fmpz_mod_mat, fmpz_poly

from principal_mersenne_sign_linear import rotation_counts
from principal_mersenne_power_sign import bit


def transfer(v):
    """Signed popcount correlation, reading least significant bits first."""
    rows = [[0]*v for _ in range(v)]
    for carry, row in enumerate(rows):
        for digit in (0, 1):
            dest, output = divmod(carry+v*digit, 2)
            row[dest] += (-1)**(digit+output)
    return rows


def trace(power):
    return sum(int(power[j, j]) for j in range(power.nrows()))


def pair(n, modulus):
    """Return a_n and a_(n+1) for trace roots with sum 1 and product 2."""
    if n == 0:
        return 2, 1
    a, b = pair(n//2, modulus)
    q = pow(2, n//2, modulus)
    middle = (a*b-q) % modulus
    if n % 2:
        return middle, (b*b-4*q) % modulus
    return (a*a-2*q) % modulus, middle


def low_count(p, width):
    modulus = (4*p) << width
    a, _ = pair(p, modulus)
    direct = fmpz_mod_mat(transfer(3), fmpz_mod_ctx(modulus))**p
    assert (trace(direct)-1-a) % modulus == 0
    numerator = (pow(2, p, modulus)-1-a) % modulus
    assert numerator % (8*p) == 4*p
    return numerator//(4*p)


def small_counts():
    assert fmpz_mat(transfer(3)).charpoly() == fmpz_poly([-2, 3, -2, 1])
    for p in (5, 7, 11, 13, 17, 19, 23):
        m = (1 << p)-1
        counts = rotation_counts(p, (3, 5, 7, 11))
        for v, tallies in counts.items():
            signed = trace(fmpz_mat(transfer(v))**p)
            flips = sum(tallies.values())
            assert 4*p*flips+signed == 1 << p
            assert flips % 2 == bit(v, m)
            if v == 3:
                assert low_count(p, p) == flips
        print("p, V=3 total and nonunit flip orbits",
              p, sum(counts[3].values()), sum(counts[3].values())-counts[3][m])


def bernstein_split(coefficients):
    """Bisect a Bernstein interval, multiplying all coefficients by 2**degree."""
    n = len(coefficients)-1
    left, right = [], []
    row = coefficients
    for i in range(n+1):
        left.append(row[0] << (n-i))
        right.append(row[-1] << (n-i))
        row = [a+b for a, b in zip(row, row[1:])]
    return left, right[::-1]


def five_bit_bound():
    # Autocorrelations within each of the nine carry-to-carry entries.
    corr = [0]*11
    for carry in range(3):
        for dest in range(3):
            signs = []
            for x in range(32):
                next_carry, y = divmod(3*x+carry, 32)
                if next_carry == dest:
                    signs.append((-1)**(x.bit_count()+y.bit_count()))
            for j in range(len(signs)):
                corr[j] += sum(a*b for a, b in zip(signs, signs[j:]))
    assert corr == [96, -9, -10, 9, -4, -1, 10, -3, -8, -5, 6]
    # cos(theta)=2t-1, 0<=t<=1. Build the squared Frobenius norm in t.
    x = fmpz_poly([-1, 2])
    previous, current = fmpz_poly([1]), x
    polynomial = previous*corr[0]
    for c in corr[1:]:
        polynomial += 2*c*current
        previous, current = current, 2*x*current-previous
    n = polynomial.degree()
    scale = factorial(n)
    initial = [sum(int(polynomial[j])*comb(k, j)*(scale//comb(n, j))
                   for j in range(k+1)) for k in range(n+1)]
    intervals = [initial]
    for _ in range(2):
        intervals = [child for row in intervals for child in bernstein_split(row)]
        scale <<= n
    bound = max(map(max, intervals))
    assert 60*bound == 10549*scale
    assert bound < 176*scale and 176**2 < 2**15
    print("five-bit squared Frobenius bound", bound//gcd(bound, scale),
          "/", scale//gcd(bound, scale))


def progression_checks():
    checks = 0
    for p in (9, 11, 13, 15, 17, 19):
        m = (1 << p)-1
        x = np.arange(m+1, dtype=np.int64)
        negative = (np.bitwise_count(x) ^ np.bitwise_count(3*x % m)) % 2
        negative[-1] = 0
        signs = 1-2*negative.astype(np.int64)
        blocks, tail = divmod(p, 5)
        for q in (1, 3, 7, 23, 31, 47, 127):
            for residue in range(q):
                total = int(signs[residue::q].sum())
                assert total**2 <= 9*4**tail*176**blocks
                checks += 1
    print("progression checks", checks)


def flip_block(q):
    """Short multiple of q that toggles the parity without an end-around carry."""
    a = q if q % 4 == 3 else 3*q
    t = (3*a).bit_length()-1
    block = a*((1 << t)+1)
    assert block % q == 0
    assert (block.bit_count()+(3*block).bit_count()) % 2 == 1
    assert (3*block).bit_length() <= 2*q.bit_length()+7
    return block


def minor(p, q, size):
    """Find columns forming a literal identity minor across the low h bits."""
    m = (1 << p)-1
    h = q.bit_length()
    width = 2*p.bit_length()
    assert q <= 1 << (p//5) and m % q == 0 and size <= q
    assert p >= 4*h+width+9
    toggle = flip_block(q) << (2*h+width+2)
    inverse = pow(1 << h, -1, q)
    largest = 0
    for j in range(size):
        for t in range(1 << width):
            column = ((-j*inverse % q)+q*t) << h
            diagonal = column+j
            if (diagonal.bit_count()+(3*diagonal).bit_count()) % 2 == 0:
                column += toggle
            if all(gcd(column+i, m) == 1 for i in range(size) if i != j):
                break
        else:
            raise AssertionError("No admissible column")
        largest = max(largest, t)
        assert column % (1 << h) == 0 and 3*(column+size-1) < m
        for i in range(size):
            x = column+i
            selected = gcd(x, m) > 1 and (x.bit_count()+(3*x % m).bit_count()) % 2
            assert bool(selected) == (i == j)
    print("p, q, identity minor, largest trial index", p, q, size, largest)


def main():
    start = process_time()
    small_counts()
    five_bit_bound()
    progression_checks()
    for q in range(3, 1 << 14, 2):
        flip_block(q)
    for p, q, size in ((73, 439, 439), (83, 167, 167), (113, 3391, 300)):
        minor(p, q, size)
    for p in (335_545_417, 335_546_531, 335_550_647, 335_564_927, 337_223_773):
        assert fmpz(p).is_prime()
        print("p, V=3 flip orbits mod 2^128", p, f"{low_count(p, 128):032x}")
    print("CPU seconds", round(process_time()-start, 4))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    main()
