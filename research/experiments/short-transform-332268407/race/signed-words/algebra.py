"""Algebraic composite witnesses for the signed odd coefficient grid."""

from math import gcd, isqrt


FIRST_N = 332_192_807
ROWS = 16_384
MAX_U = 8_191


def _composite_rows():
    """Mark composite exponents in the short interval for u = -1."""
    flags = bytearray(ROWS)
    for divisor in range(2, isqrt(FIRST_N + ROWS - 1) + 1):
        start = max(divisor * divisor - FIRST_N, (-FIRST_N) % divisor)
        for row in range(start, ROWS, divisor):
            flags[row] = 1
    return flags


def _powers():
    """For each odd perfect power k > 1, keep the greatest e with k = b**e."""
    powers = {}
    exponent = 2
    while 3**exponent <= MAX_U:
        for base in range(3, isqrt(MAX_U) + 1, 2):
            k = base**exponent
            if k > MAX_U:
                break
            powers[k] = exponent
        exponent += 1
    return powers


def exclusions():
    """Yield unique (row, column, kind) with n = FIRST_N + row, u = 2*column - MAX_U.

    For k = |u| the candidate is k*2**n + sign(u). If k*2**n = x**d
    with d > 1, x-1 divides the minus case and x+1 divides the plus case
    for odd d. These are proper factors when x > 2 (x >= 2 for plus).
    """
    for row, composite in enumerate(_composite_rows()):
        n = FIRST_N + row
        if composite:  # Choose d a proper divisor of n, so x = 2**(n/d) >= 4.
            yield row, (MAX_U - 1) // 2, "x^d-1"
        if n & (n - 1):  # n has an odd divisor d > 1.
            yield row, (MAX_U + 1) // 2, "x^d+1"

    for k, exponent in _powers().items():
        minus = (MAX_U - k) // 2
        plus = (MAX_U + k) // 2
        for row in range(ROWS):
            n = FIRST_N + row
            # The maximal exponent of k*2**n is the gcd since k is odd.
            common = gcd(exponent, n)
            if common > 1:
                yield row, minus, "x^d-1"
            if common & (common - 1):
                yield row, plus, "x^d+1"
            elif exponent % 4 == 0 and n % 4 == 2:
                # 4*y**4 + 1 = (2*y**2 - 2*y + 1)(2*y**2 + 2*y + 1).
                # Here y = k**(1/4) * 2**((n-2)/4) >= 3.
                yield row, plus, "sophie-germain"
