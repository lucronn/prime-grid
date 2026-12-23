"""Exact split NTT control for the real quartic. No large candidate powers."""

from collections import Counter
from math import isqrt, prod
from random import Random
from time import process_time


FIELDS = ((2013265921, 31), (1811939329, 13), (998244353, 3), (469762049, 3))
WIDTH = 40
BASE = 1 << WIDTH
L = 1 << 256
TARGET_K = 83_048_208


def shape(k):
    digits = (k+7+WIDTH-1)//WIDTH
    length = 1 << (2*digits-2).bit_length()
    limit = 7*digits*(BASE//2)**2
    assert prod(p for p, _ in FIELDS) > 2*limit
    return digits, length, limit


def power_basis(point):
    a, b, c, d = point
    return a-2*c, b-3*d, c, d


def multiply(left, right):
    """Reference in the ordinary polynomial basis over Z."""
    coeff = [0]*7
    for i, a in enumerate(power_basis(left)):
        for j, b in enumerate(power_basis(right)):
            coeff[i+j] += a*b
    for i in (6, 5, 4):
        coeff[i-2] += 4*coeff[i]
        coeff[i-4] -= 2*coeff[i]
    a, b, c, d = coeff[:4]
    return a+2*c, b+3*d, c, d


def field_data(p, g, length):
    assert (p-1) % length == 0
    omega = pow(g, (p-1)//length, p)
    assert pow(omega, length//2, p) == p-1
    zeta = pow(g, (p-1)//16, p)
    roots = [(pow(zeta, i, p)+pow(zeta, 16-i, p)) % p for i in (1, 7, 3, 5)]
    assert len(set(roots)) == 4
    assert all((x**4-4*x*x+2) % p == 0 for x in roots)
    basis = [(1, x, (x*x-2) % p, (x**3-3*x) % p) for x in roots]
    inverse = []
    for i, column in enumerate(zip(*basis)):
        scale = pow(4 if i == 0 else 8, -1, p)
        inverse.append(tuple(scale*a % p for a in column))
    assert all(sum(x*y for x, y in zip(row, col)) % p == (i == j)
               for i, row in enumerate(inverse) for j, col in enumerate(zip(*basis)))
    return omega, basis, inverse


def transform(values, root, p):
    """Radix-two transform with positive exponents, unnormalized."""
    size = len(values)
    if size == 1:
        return values
    half = size//2
    even = transform(values[::2], root*root % p, p)
    odd = transform(values[1::2], root*root % p, p)
    out = [0]*size
    phase = 1
    for i in range(half):
        term = phase*odd[i]
        out[i] = (even[i]+term) % p
        out[i+half] = (even[i]-term) % p
        phase = phase*root % p
    return out


def apply(matrix, point, p):
    return tuple(sum(a*b for a, b in zip(row, point)) % p for row in matrix)


def split_square(columns, p, data, counts):
    root, basis, inverse = data
    spectra = [transform([x % p for x in col], root, p) for col in columns]
    squared = []
    for point in zip(*spectra):
        lanes = apply(basis, point, p)
        result = apply(inverse, tuple(x*x % p for x in lanes), p)
        assert result == tuple(x % p for x in multiply(point, point))
        squared.append(result)
    counts["frequency comparisons"] += len(squared)
    scale = pow(len(squared), -1, p)
    backwards = pow(root, -1, p)
    return [[x*scale % p for x in transform(col, backwards, p)] for col in zip(*squared)]


def center(value, modulus):
    return (value+modulus//2) % modulus-modulus//2


def limbs(value, digits, length):
    result = [0]*length
    for i in range(digits):
        result[i] = center(value, BASE)
        value = (value-result[i])//BASE
    assert value == 0
    return result


def exact_square(point, k, data, counts):
    digits, length, limit = shape(k)
    columns = [limbs(x, digits, length) for x in point]
    lifted = [[0]*length for _ in range(4)]
    modulus = 1
    for number, (p, _) in enumerate(FIELDS, 1):
        residues = split_square(columns, p, data[p], counts)
        inverse = pow(modulus, -1, p)
        for row, values in zip(lifted, residues):
            for i, value in enumerate(values):
                row[i] += ((value-row[i])*inverse % p)*modulus
        modulus *= p
        if number == 2:
            short = [[center(c, modulus) for c in row] for row in lifted]
    result = []
    for row, truncated in zip(lifted, short):
        coeff = [center(c, modulus) for c in row]
        assert max(map(abs, coeff)) <= limit and not any(coeff[2*digits-1:])
        counts["CRT coefficients"] += len(coeff)
        counts["short CRT errors"] += sum(x != y for x, y in zip(coeff, truncated))
        result.append(sum(x << (WIDTH*i) for i, x in enumerate(coeff)))
    assert tuple(result) == multiply(point, point)
    counts["integer squares"] += 1
    return result


def check_reduction(square, gamma, x, k):
    """Use the complete integer product for an independent Montgomery check."""
    radix = 1024 << k
    inverse = (1,)+tuple(-a for a in gamma[1:])
    assert x*x % radix == 0
    assert tuple(a % radix for a in multiply(gamma, inverse)) == (1, 0, 0, 0)
    quotient = tuple(center(a, radix) for a in multiply(square, inverse))
    numerator = [a-b for a, b in zip(square, multiply(gamma, quotient))]
    assert all(a % radix == 0 for a in numerator)
    assert max(abs(a//radix) for a in numerator) < 16 << k


def replay():
    counts = Counter()
    rng = Random(20261218)
    for p, _ in FIELDS:
        assert all(p % d for d in range(2, isqrt(p)+1))
    for k in (1032, 1280, 1664):
        digits, length, _ = shape(k)
        data = {p: field_data(p, g, length) for p, g in FIELDS}
        big = 1 << k
        x = big//L
        bound = 32*big
        tie = sum((-BASE//2) << (WIDTH*i) for i in range(digits-1))
        for sign in (-1, 1):
            for m in (L//8+1, 3*L//16+1, L//4-1):
                t = (1+sign)*L+sign*m
                gamma = (1, sign*big, -t*x, sign*t*x)
                shifted = (1, 1+sign*big, -t*x, sign*t*x)
                edge = (-bound, bound-1, -bound+1, bound)
                dense = tuple(rng.randint(-bound, bound) for _ in range(4))
                for point in (gamma, shifted, edge, (tie, -tie, tie, -tie), dense):
                    assert max(map(abs, point)) <= bound
                    square = exact_square(point, k, data, counts)
                    check_reduction(square, gamma, x, k)
        print("Exponent, digit count, padded length", k, digits, length)
    assert counts["short CRT errors"] > 0
    print("Checked", dict(counts))


def cost():
    k = TARGET_K
    digits, length, limit = shape(k)
    for p, g in FIELDS:
        field_data(p, g, length)
    state = (4*(k+7)+7)//8
    spectrum = 4*len(FIELDS)*length*4
    steps = 4*k-1
    paths = 4_725_323+1
    bandwidth = 320*10**9
    reserve = 75*86400+2**24/1000
    print("Target digits, length, CRT minimum, CRT product", digits, length,
          2*limit+1, prod(p for p, _ in FIELDS))
    print("Target state, spectral bytes, steps, paths", state, spectrum, steps, paths)
    for label, traffic in (("write", state), ("read/write", 2*state),
                           ("spectral spill", 2*state+2*spectrum),
                           ("unfused stages", 2*state+2*spectrum*(2*(length.bit_length()-1)+1))):
        seconds = traffic*steps/bandwidth
        years = (seconds*paths+reserve)/(365*86400)
        print(label, "bytes, ms/step, days/path, years",
              traffic, 1000*traffic/bandwidth, seconds/86400, years)
    print("One-year bytes/step after reserve", (365*86400-reserve)*bandwidth/(paths*steps))


if __name__ == "__main__":
    start = process_time()
    replay()
    cost()
    print("CPU seconds", process_time()-start)
