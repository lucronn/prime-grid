"""Check the ZERO core via signed operands and independent Lambert coefficients."""

from functools import cache
from itertools import product
from math import isqrt
from time import process_time

from flint import ctx

from proth_diffusion_jointmask import ZERO


MAX_V = 80
OFFSETS = range(1, 16, 2)
# Largest Laurent pole is 1 + 2*3 + 4*7 = 35.
PRECISION = 36
MASK = (1 << PRECISION)-1
DELTA_UNIT = sum(1 << (i*i-1) for i in range(1, isqrt(PRECISION)+1, 2))
SQRT_UNIT = sum(1 << ((i*i-1)//2) for i in range(1, isqrt(2*PRECISION-1)+1, 2))


@cache
def final_bit(d, e):
    """After ten positions, the common shift 1024*v has become v."""
    result = 0
    for v in range(MAX_V+1):
        left, right = -d-v, -e-v
        if left & right & 1:
            continue
        if (-(left//2), -(right//2)) in ZERO:
            result |= 1 << v
    return result


@cache
def responses(remaining, p, q, d, e):
    """Read signed operands directly, with one output bit for each v."""
    result = 0
    if not remaining:
        # Sum the unrestricted remaining digits, including their final low bits.
        for s in range((80-d)//14+1):
            if s & ~(q+2*s):
                continue
            for r in range((80-d-14*s)//3+1):
                if not r & ~(p+2*r+4*s):
                    result ^= final_bit(d+3*r+14*s, e+r+10*s)
        return result

    for r, s in product(range(1+p%2), range(1+q%2)):
        left, right = -d-3*r-14*s, -e-r-10*s
        if left & right & 1:
            continue
        result ^= responses(remaining-1, (p+2*r+4*s)//2, (q+2*s)//2,
                            -(left//2), -(right//2))
    return result


def multiply(a, b):
    result = 0
    while b:
        bit = b & -b
        result ^= a << (bit.bit_length()-1)
        b ^= bit
    return result & MASK


@cache
def power(unit, exponent):
    # Every unit raised to 64 equals one modulo q^36.
    assert unit & 1
    exponent %= 64
    result = 1
    while exponent:
        if exponent & 1:
            result = multiply(result, unit)
        unit = multiply(unit, unit)
        exponent //= 2
    return result


@cache
def root(j, a):
    """Use Delta*A_j^2 = X(q^(2^(j-1)), q^a), counting odd multiples."""
    modulus = 1 << j
    least = min(a % modulus, -a % modulus)
    stop = least+2*PRECISION
    unit = 0
    for divisor in range(least, stop, 2):
        if divisor % modulus not in (least, modulus-least):
            continue
        for n in range(divisor, stop, 2*divisor):
            unit ^= 1 << ((n-least)//2)
    return (least-1)//2, multiply(unit, power(SQRT_UNIT, -1))


def constant_term(q, k, epsilon, d, a):
    degree, unit = -d, power(DELTA_UNIT, d)
    for j, exponent in enumerate((epsilon, k, 2*q), 3):
        order, series = root(j, a)
        degree += order*exponent
        unit = multiply(unit, power(series, -exponent))
    assert degree < PRECISION
    return (unit >> degree) & 1 if degree >= 0 else 0


def check():
    """Solve the eight-column system for all 81 right sides at once."""
    basis = {}
    rows = 0
    for q, k, epsilon, d in product(range(3), range(3), range(2), range(19)):
        p = 2*q+k
        values = responses(10, p, q, d, d-p-epsilon)
        row = sum(constant_term(q, k, epsilon, d, a) << i
                  for i, a in enumerate(OFFSETS))
        while row:
            pivot = row.bit_length()-1
            if pivot not in basis:
                basis[pivot] = row, values
                break
            existing, right = basis[pivot]
            row ^= existing
            values ^= right
        if not row:
            assert not values, (q, k, epsilon, d, values)
        rows += 1

    assert len(basis) == len(OFFSETS)
    columns = []
    for i in range(len(OFFSETS)):
        row, values = basis[i]
        for j, earlier in enumerate(columns):
            if (row >> j) & 1:
                values ^= earlier
        columns.append(values)
    codes = bytes(sum(((col >> v) & 1) << j for j, col in enumerate(columns))
                  for v in range(MAX_V+1))
    print("States, rank, coefficients", rows, len(basis), rows*len(codes))
    print("Codes v=0..80", codes.hex(" "))
    return codes


if __name__ == "__main__":
    from proth_diffusion_core import decode

    ctx.threads = 1
    start = process_time()
    codes = check()
    assert codes == bytes(decode())
    print("All 81 codes match the Catalan calculation")
    print("CPU seconds", round(process_time()-start, 4))
