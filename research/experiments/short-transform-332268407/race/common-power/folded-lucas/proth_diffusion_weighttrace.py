"""Trace each valuation of the binary weight onto Laurent powers of Delta."""

from functools import cache
from math import isqrt
from time import process_time

from flint import ctx

from proth_diffusion_bands import monomials, radix_rows
from proth_diffusion_recode import combine, impose
from proth_diffusion_scalar import power
from proth_diffusion_stripfrontcheck import raw_series
from proth_diffusion_trunc import ODDS, section, series

# Bits in order 1,3,...,15 up to sign modulo 32. Columns use n = 1,3,5,7 mod 8.
DIVISORS = {
    2: (0x4D, 0x8E, 0xD4, 0xE8),
    3: (0xAA, 0xCC, 0xAA, 0xCC),
    4: (0x69,) * 4,
    5: (0xF0,) * 4,
    6: (0xF0,) * 4,
    7: (0x0F,) * 4,
}
PADDING = 4
ODD_CLASSES = range(1, 64, 2)
INITIAL = frozenset({(0, 1, 1, 1, -2, 0)})


def dickson(limit):
    """Compare the bounded quadratic trace with literal digit recursion."""
    assert not limit & (limit - 1)
    direct = radix_rows((limit - 1) ** 2)
    result = [0] * limit
    for u in range(limit // 2):
        previous, current = 0, 1
        for _ in range(2, 2 * limit - 4 * u):
            previous, current = current, current ^ (previous << 1)
        suffix = sum(1 << (4 * i) for i in monomials(direct(u)))
        for digit in monomials(current):
            result[2 * u + digit] ^= suffix << digit
    assert all(row == direct(i) for i, row in enumerate(result))
    return sum(row.bit_count() for row in result)


@cache
def state(depth):
    return section(state(depth - 1)) if depth else INITIAL


def odd_input(j):
    """Keep a representative with the same odd coefficients, removing S."""
    rows = state(j + 2)
    square = (0, 1 << (j % 2), 0, 0, 0, 0)
    assert square in rows
    rows = rows - {square}
    assert all(not s and not h for _, s, _, _, _, h in rows)
    if not j % 2:
        rows ^= {(1, 0, 0, 0, 0, 0)}
    return rows


def degree_bound(rows):
    """Infinity pole bound for an arbitrary odd q-residue projection."""
    result = 0
    for i in ODD_CLASSES:
        child = rows
        for k in range(6):
            bit = i >> k & 1
            child = section({(d - bit, *exponents) for d, *exponents in child})
        theta_cost = sum((85, 42, 20, 8, 16, 32)[k] for k in monomials(i))
        for d, s, x, y, z, h in child:
            assert s == h == 0
            result = max(result, theta_cost + 32 * (2 * d + x + 3 * y + 7 * z))
    return result


@cache
def delta_power(exponent, top):
    """Pack the q expansion at degrees -4 through top, inclusive."""
    assert -PADDING <= exponent <= top
    size = top - exponent + 1
    unit = sum(1 << (i * i - 1) for i in range(1, isqrt(size) + 1, 2))
    return power(unit, exponent, size) << (exponent + PADDING)


def to_laurent(bits, top):
    """Recover a Laurent polynomial triangularly using Delta=q+O(q^9)."""
    result = 0
    while bits:
        low = bits & -bits
        exponent = low.bit_length() - 1 - PADDING
        bits ^= delta_power(exponent, top)
        result |= low
    return result


def trace_polynomials():
    """One table of 32 odd q-residues per level, including negative terms."""
    assert state(8) == state(10) and state(8) != state(9)
    bounds = [degree_bound(odd_input(j)) for j in range(8)]
    assert bounds == [299, 331] + [223] * 6
    cutoff = max(bound << j for j, bound in enumerate(bounds))
    branches = {a: raw_series(a, cutoff + PADDING + 1)[1] for a in ODDS}
    tables = []
    for j, top in enumerate(bounds):
        table = {}
        for r in ODD_CLASSES:
            trace = 0
            for a, branch in branches.items():
                residue = a * a * r % 64
                first = (residue + PADDING) % 64 - PADDING
                for n in range(first, top + 1, 64):
                    trace |= int(branch[(n << j) + PADDING]) << (n + PADDING)
            table[r] = to_laurent(trace, top)
        tables.append(table)
    return tables


def divisor_traces(tables):
    """Prove the masks by matching the complete bounded traces."""
    top = degree_bound({(1, 0, 0, 0, 2, 0)})
    assert top <= 331
    top = max(top, 223)
    lambert = {a: series(a, top + 1)[0] for a in ODDS}
    for j, masks in DIVISORS.items():
        for r in ODD_CLASSES:
            trace = 0
            for a in ODDS:
                mask = masks[(r % 8) // 2]
                progressions = [
                    min(a * b % 32, -a * b % 32)
                    for i, b in enumerate(ODDS)
                    if mask >> i & 1
                ]
                marked = combine(lambert[b] for b in progressions)
                for n in range(a * a * r % 64, top + 1, 64):
                    trace |= (marked >> n & 1) << (n + PADDING)
            assert to_laurent(trace, top) == tables[j][r]
    print("Divisor comparisons, common upper bound", len(DIVISORS) * 32, top)


def summarize(tables):
    combined = {}
    exponents = set()
    for j, table in enumerate(tables):
        local = {}
        impose(local, table.values())
        impose(combined, table.values())
        exponents.update(i - PADDING for row in table.values() for i in monomials(row))
        inverse = [r for r, row in table.items() if row >> (PADDING - 1) & 1]
        zeros = [r for r, row in table.items() if not row]
        assert inverse == {0: [15, 31], 1: [31, 39]}.get(j, [])
        assert len(zeros) == (4 if j >= 2 else 0)
        assert len(local) == (16, 20, 9, 9, 9, 9, 9, 9)[j]
        print(
            "Level, rank, inverse classes, zero classes", j, len(local), inverse, zeros
        )
    assert len(combined) == 20 and len(exponents) == 24
    assert min(exponents) == -1 and max(exponents) == 79
    print("Combined rank and powers", len(combined), sorted(exponents))


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    print("Quadratic trace counts", [dickson(1 << i) for i in range(1, 9)])
    polynomials = trace_polynomials()
    summarize(polynomials)
    divisor_traces(polynomials)
    print("CPU seconds", round(process_time() - start, 4))
