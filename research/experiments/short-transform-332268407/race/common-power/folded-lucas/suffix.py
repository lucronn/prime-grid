"""Sufficient proof lengths for odd multipliers in k*2^m ± 1."""

from math import isqrt
from typing import NamedTuple

from flint import fmpz


class Schedule(NamedTuple):
    order_bits: int
    descent_limit: int


def schedule(m, multiplier_bits):
    """Least s satisfying the two conservative bit bounds for k < 2**multiplier_bits."""
    b = multiplier_bits
    if b < 1 or m < 1:
        raise ValueError("expected positive bit lengths")

    def limit(s):
        h = 4*s - m
        steps = (h - b - 6) // (2*b)
        if steps < 1 or steps*(h-1-2*b) < m-3*s+b+2:
            return 0
        return steps

    low, high = m//4, m//3
    if not limit(high):
        raise ValueError("no sufficient descent schedule for these bit lengths")
    while low + 1 < high:
        mid = (low + high)//2
        if limit(mid):
            high = mid
        else:
            low = mid
    return Schedule(high, limit(high))


def verify(k, m, sign, seed, order_bits=None):
    """A true result proves primality. The sign is the constant term in k*2^m + sign.

    For −1 the seed is a trace after incorporating the odd multiplier.
    For +1 it is a scalar residue. Earlier checkpoints may use a larger s.
    """
    if not isinstance(k, int) or not isinstance(m, int) or k <= 0 or k % 2 == 0:
        raise ValueError("expected a positive odd multiplier and an integer exponent")
    if not isinstance(sign, int) or sign not in (-1, 1):
        raise ValueError("expected sign −1 or +1")
    if k == 3 and sign == 1 and m >= 9 and order_bits is not None:
        # Reciprocity supplies the odd order factor in principal_quarterthree.md.
        minimum = (m+3)//4
    else:
        minimum = schedule(m, k.bit_length()).order_bits
    s = minimum if order_bits is None else order_bits
    if not isinstance(s, int) or not minimum <= s <= m:
        raise ValueError("insufficient order bound or unsupported checkpoint depth")
    if m % 3 == 0 and fmpz(k).root(3)**3 == k:
        return False
    if sign == -1 and m % 2 == 0 and isqrt(k)**2 == k:
        return False

    modulus = (fmpz(k) << m) + sign
    if not isinstance(seed, (int, fmpz)) or not 0 <= seed < modulus:
        raise ValueError("expected a canonical residue")
    x = fmpz(seed)
    if sign == -1:
        for _ in range(s-2):
            x = (x*x-2) % modulus
        return x == 0
    for _ in range(s-1):
        x = (x*x) % modulus
    return x == modulus-1
