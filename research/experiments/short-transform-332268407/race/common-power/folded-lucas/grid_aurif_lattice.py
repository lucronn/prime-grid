"""Certify the long-line exclusion, period cutoff, and one exact sign pattern."""

from collections import Counter
from math import isqrt, prod
from time import process_time

from gmpy2 import gcd, mpz, powmod

from grid_aurif_lcm import survivor_mask
from grid_aurif_tower import ROWS, WIDTH, first_columns, label
from grid_straight_check import LAST, prime, primes_through


MAX_LINE = 2_020
Q = 2_888_050_001


def long_directions():
    # For 2021 collinear hits one gap has both |db| <= 16294/2020
    # and |da + db log2(5)| < 512/2020. All comparisons are exact.
    directions = []
    for db in range(1, (len(ROWS)-1)//MAX_LINE+1):
        floor = (5**(MAX_LINE*db)).bit_length()-1
        for da in range(-3*db, 0):
            if -WIDTH <= MAX_LINE*da + floor < WIDTH:
                directions.append((da, db))
    assert directions == [(-7, 3), (-14, 6)]
    print("Possible gaps on a longer line", directions)


def line_check(starts, multiplier, factors):
    """Normalize every (-7,3) line to one of the first three rows."""
    two = mpz(1) << 43_750
    five = mpz(5)**18_750
    modulus = two-five if multiplier == 1 else two+five
    step = 6250*multiplier
    product = mpz(1)
    count = 0
    for row in range(3):
        # On row row+3k the normalized a-coordinate is a+7k.
        normalized = [starts[j]+7*((j-row)//3) for j in range(row, len(ROWS), 3)]
        lo, hi = min(normalized), max(normalized)+WIDTH
        y = 2*ROWS[row]+1
        value = powmod(2, step*lo, modulus)*powmod(5, step*y//2, modulus) % modulus
        for _ in range(lo, hi):
            product = product*(value-1) % modulus
            value = (value << step) % modulus
        count += hi-lo
    common = gcd(product, modulus)
    assert count == 2093 and common == prod(factors)
    assert all(p <= LAST and prime(p) for p in factors)
    print("Power, lines, exact GCD", multiplier, count, common)


def sign_check(starts):
    """Derive the sign by a character and check both quartics independently."""
    q, p, r = Q, 979, 119
    assert all(q % d for d in primes_through(isqrt(q)))
    u, v = pow(2, 6250, q), pow(5, 3125, q)
    assert p == 11*89 and pow(u, p, q) == 1
    assert pow(u, 11, q) != 1 and pow(u, 89, q) != 1
    assert pow(u, r, q)*v % q == 1
    zeta = pow(3, (q-1)//5, q)
    root = (zeta + pow(zeta, -1, q) - pow(zeta, 2, q) - pow(zeta, -2, q)) % q
    assert zeta != 1 and pow(zeta, 5, q) == 1 and root**2 % q == 5
    assert pow(2, 625*p, q) == q-1
    assert pow(2, 625*r, q)*pow(root, 625, q) % q == pow(zeta, 4, q)
    print("q, zeta, square root of five", q, zeta, root)

    mask = survivor_mask()
    raw, surviving = Counter(), Counter()
    character = (0, 1, -1, -1, 1)
    assert p > WIDTH
    for row, (b, start) in enumerate(zip(ROWS, starts)):
        y = 2*b+1
        column = (r*y-start) % p
        if column >= WIDTH:
            continue
        a = start+column
        x = (a-r*y)//p
        sign = (1 if x % 2 else -1)*character[y % 5]
        t = pow(2, 625*a, q)*pow(5, 625*b+312, q) % q
        assert (label(t) % q == 0) == (sign == 1)
        assert (label(-t) % q == 0) == (sign == -1)
        raw[sign] += 1
        if sign and mask[row, column] & (1 if sign == 1 else 2):
            surviving[sign] += 1
    assert raw == {0: 1704, 1: 3409, -1: 3409}
    assert surviving == {1: 1323, -1: 1328}
    print("Raw signs including exclusions, surviving signs", raw, surviving)
    return surviving.total()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    start_time = process_time()
    starts = list(first_columns())
    long_directions()
    line_check(starts, 1, (11, 31, 71, 251, 311, 1871, 246251, 744251))
    line_check(starts, 2, (101, 15901, 112501, 562501, 412001, 1427501, 6025001))
    hits = sign_check(starts)
    assert hits > MAX_LINE
    area_bound = 2*WIDTH*(len(ROWS)-1)-1
    limits = area_bound//(hits-2), area_bound//(hits-1)
    assert limits == (6298, 6296)
    print("Maximum period to tie or beat, strictly beat", limits)
    print("CPU seconds", process_time()-start_time)
