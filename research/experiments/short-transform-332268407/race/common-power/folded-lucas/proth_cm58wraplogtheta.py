"""Finite binary section ranks for the raw theta coefficients and fractional divisor powers."""

from math import isqrt, prod
from time import process_time

from flint import arb, ctx, fmpq, fmpq_mat, fmpz

from proth_cm58wraplogheat import TIMES, WEIGHTS
from proth_eta import EXPONENT


def eta(count):
    """Return E_6^3/E_1 mod two as packed bits, using Jacobi, Euler and Frobenius."""
    mask = (1 << count)-1
    result = 0
    i = 0
    while 3*i*(i+1) < count:
        result |= 1 << (3*i*(i+1))
        i += 1
    scale = 1
    while scale < count:
        updated = result
        j = 1
        while scale*j*(3*j-1)//2 < count:
            updated ^= result << (scale*j*(3*j-1)//2)
            updated ^= result << (scale*j*(3*j+1)//2)
            j += 1
        result = updated & mask
        scale *= 2
    return result.to_bytes((count+7)//8, "little")


def rank(rows):
    basis = {}
    for row in rows:
        while row:
            pivot = row & -row
            if pivot not in basis:
                basis[pivot] = row
                break
            row ^= basis[pivot]
    return len(basis)


def test_sections():
    count = 1 << 16
    raw = eta(count)
    values = [(raw[i//8] >> (i % 8)) & 1 for i in range(count)]
    # Independent Lambert series, one toggle per divisor in class 1 modulo 6.
    divisor_parity = [1]*count
    for d in range(7, 24*(count-1)+18, 6):
        start = -17*pow(24, -1, d) % d
        for i in range(start, count, d):
            divisor_parity[i] ^= 1
    assert values == divisor_parity
    for r, j in ((3, 8), (5, 7), (7, 6), (9, 5), (11, 4)):
        size = 1 << j
        stride = 1 << (r-3)
        offset = (2*stride-2)//3
        rows = [sum(values[offset+stride*(u+size*v)] << v for v in range(size)) for u in range(size)]
        print("r, cut, dimension, binary rank", r, j, size, rank(rows))


def witness_matrix(r, j, d, digits, spacing):
    """Small identity minor using exact odd cross valuations at the prime five."""
    assert r >= 3 and r % 2 and 0 < digits <= d
    assert spacing*5**(2*digits) < 1 << j and spacing % 5 != 0 and spacing % 2 == 1
    rows = [spacing*sum((k//5**i % 5)*5**(2*i+1) for i in range(digits))
            for k in range(5**digits)]
    constant = 17*5**(2*d)
    dyadic = 1 << (r+j)
    columns = []
    for u in rows:
        first = 1 + ((2+3*u) << r)
        target = first*pow(constant, -1, dyadic) % dyadic
        root = 1
        for t in range(3, r+j):
            if (root*root-target) & (1 << t):
                root += 1 << (t-1)
        odd = 51*spacing
        b = root + dyadic*((1-root)*pow(dyadic, -1, odd) % odd)
        n = constant*b*b
        v, rem = divmod(n-first, 3*dyadic)
        assert rem == 0 and v >= 0
        columns.append(v)
    return [[1+((2+3*(u+(v << j))) << r) for v in columns] for u in rows]


def heat(exponents, t):
    return prod((t+j)/(j+1) for e in exponents for j in range(e))/t


def valuation(value):
    def order(n):
        return (abs(n) & -abs(n)).bit_length()-1
    return order(value.numerator)-order(value.denominator)


def verify_witness(params, test_heat):
    matrix = witness_matrix(*params)
    size = len(matrix)
    factors = [[[e for _, e in fmpz(n).factor()] for n in row] for row in matrix]
    for i, row in enumerate(factors):
        for j, exponents in enumerate(row):
            assert prod(e+1 for e in exponents)//2 % 2 == int(i == j)
    print("Explicit theta identity, size, maximum bits", size, max(max(row) for row in matrix).bit_length())
    if test_heat:
        tables = [[[heat(exponents, t) for exponents in row] for row in factors] for t in TIMES]
        combined = [[sum(w*table[i][j] for w, table in zip(WEIGHTS, tables))
                     for j in range(size)] for i in range(size)]
        margins = []
        for table in tables+[combined]:
            values = [[fmpq(x.numerator, x.denominator) for x in row] for row in table]
            assert fmpq_mat(values).det() != 0
            gaps = [valuation(table[i][j])-valuation(table[j][j]) for i in range(size)
                    for j in range(size) if i != j and table[i][j]]
            gap = min(gaps, default=float("inf"))
            assert gap > 0
            margins.append(gap)
        print("Exact heat ranks and minimum column valuation gaps", size, margins)


def bounds():
    r, j, d, digits = 100_000_003, 29_000_000, 15_000_000, 6_000_000
    cutoff = 1 << 19
    prime = bytearray([1])*(cutoff+1)
    prime[:2] = bytes(2)
    for i in range(2, isqrt(cutoff)+1):
        if prime[i]:
            prime[i*i::i] = bytes((cutoff-i*i)//i+1)
    assert sum(prime) == 43_390
    spacing_bits = 830_000
    assert 19*sum(prime) < spacing_bits and 5**3 < 2**7
    assert 2*digits*7//3 + spacing_bits < j
    bound = 2*d*7//3 + 2*(r+j+spacing_bits) + 16
    assert 2*d % 3 == 0 and 2*digits % 3 == 0 and bound < EXPONENT
    assert 17*51*51 + 3 < 1 << 16
    off = 2*digits + EXPONENT//19
    for k, w in enumerate(WEIGHTS, 1):
        assert valuation(w) == k*(k-1)//2
        diagonal_max = -k*2*d-2*d+(2*d).bit_count()
        off_min = -k*(off-1)-off
        assert diagonal_max + 21 < off_min
    width = digits*arb(5).log()/arb(2).log()
    assert width > 13_931_568
    print("Integer bit bound, off-diagonal multiplicity bound, width log2", bound, off, float(width))


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 96
    start = process_time()
    test_sections()
    verify_witness((3, 10, 2, 2, 1), False)
    verify_witness((3, 15, 4, 1, 7*11*13), True)
    bounds()
    print("CPU seconds", round(process_time()-start, 5))
