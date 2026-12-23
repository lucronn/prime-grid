"""Finite checks for the parity-table masks, Hecke sums and rational approximants."""

from math import gcd, isqrt


MODULI = (5, 7, 9, 11, 13, 19, 23, 29, 31, 37, 41, 43)
COUNT = 1 << 26
EXPONENT = 332_192_807


def insert_row(pivots, row):
    """Eliminate from the low bit up over the binary field."""
    while row:
        pivot = row & -row
        if pivot not in pivots:
            pivots[pivot] = row
            return
        row ^= pivots[pivot]


def final_masks():
    length = 1 + sum(q-1 for q in MODULI)
    labels = range(COUNT - length, COUNT)
    pivots = {}
    for q in MODULI:
        for residue in range(q-1):
            row = sum(1 << i for i, t in enumerate(labels) if t % q == residue)
            insert_row(pivots, row)
    assert len(pivots) == 256
    insert_row(pivots, (1 << length)-1)
    assert len(pivots) == length == 257
    h_min = 2 + 3*(COUNT-length)
    assert h_min > (1 << 27) + 1
    print(f"stored rank=256 h_min={h_min} rational degree > 2^{EXPONENT+25}")
    cut = 100_000_000
    bound = 132_192_834
    assert EXPONENT + 27 == 2*cut - 1 + bound + 1
    assert 3*cut - 1 < EXPONENT
    print(f"after {cut} sections, rational degree > 2^{bound}")


def indices(series):
    while series:
        bit = series & -series
        yield bit.bit_length() - 1
        series ^= bit


def multiply(left, right, limit):
    if left.bit_count() > right.bit_count():
        left, right = right, left
    product = 0
    for i in indices(left):
        product ^= right << i
    return product & ((1 << (limit+1))-1)


def dilate(series, stride, limit):
    return sum(1 << (stride*i) for i in indices(series) if stride*i <= limit)


def divide(numerator, denominator, limit):
    assert denominator & 1
    quotient = 0
    for i in range(limit+1):
        if (numerator >> i) & 1:
            quotient |= 1 << i
            numerator ^= denominator << i
    return quotient


def theta(limit):
    w = sum(1 << (n*n) for n in range(1, isqrt(limit)+1) if n % 3)
    fourth = dilate(w, 4, limit)
    odd = w ^ fourth
    return w, odd, multiply(odd, fourth, limit)


def differential_check(limit=4096):
    w, odd, f = theta(limit)
    mask = (1 << (limit+1))-1
    euler = 1
    for n in range(1, limit+1):
        euler ^= (euler << n) & mask
    cube = multiply(euler, dilate(euler, 2, limit), limit)
    v = divide(cube, 1 ^ w, limit)
    assert multiply(dilate(w, 4, limit), dilate(v, 8, limit), limit) == f >> 1
    derivative = sum(1 << i for i in indices(v) if i & 1)
    logarithmic = divide(derivative, v, limit)
    assert logarithmic ^ dilate(logarithmic, 2, limit) == multiply(
        odd, dilate(odd, 2, limit), limit)


def hecke_check():
    inputs = range(17, 480, 24)
    length = 128
    _, odd, f = theta(max(inputs)*length)
    for n in inputs:
        pairs = sum(n % d == 0 for d in range(1, isqrt(n)+1))
        for v in range(1, length+1):
            common = gcd(n, v)
            value = 0
            for d in range(1, common+1):
                if common % d == 0:
                    value ^= (f >> (n*v//(d*d))) & 1
            assert value == (pairs & (odd >> v) & 1)
    print(f"Hecke coefficients={len(inputs)*length}")


def change_variable(series, powers):
    """Expand a z-series in the triangular basis 1,w,w²,…."""
    result = 0
    for i, power in enumerate(powers):
        if (series >> i) & 1:
            result |= 1 << i
            series ^= power
    assert series & ((1 << len(powers))-1) == 0
    return result


def section(series, stride, residue=0):
    return sum(1 << (i//stride) for i in indices(series) if i % stride == residue)


def rational_degree(series, limit):
    """Berlekamp–Massey on coefficients 1,…,limit gives the least height."""
    recent = 0
    degree = 0
    denominator = backup = shift = 1
    for i in range(limit):
        recent = (recent << 1) | ((series >> (i+1)) & 1)
        if (recent & denominator).bit_count() & 1:
            previous = denominator
            denominator ^= backup << shift
            if 2*degree <= i:
                degree = i + 1 - degree
                backup = previous
                shift = 0
        shift += 1
    numerator = multiply(series, denominator, limit)
    assert denominator & 1
    assert max(numerator.bit_length(), denominator.bit_length()) <= degree+1
    return degree, numerator, denominator


def impossible_height(series, limit, degree):
    """Check infeasibility directly by eliminating the denominator equations."""
    pivots = {}
    for k in range(degree+1, limit+1):
        row = (series >> (k-degree)) & ((1 << (degree+1))-1)
        insert_row(pivots, row)
    return (1 << degree) in pivots


def evaluate(polynomial, powers):
    result = 0
    for i in indices(polynomial):
        result ^= powers[i]
    return result


def stage_checks(target, end, exponent, powers, f, kernel):
    for i in range(3, exponent):
        stride = 1 << i
        limit = end//stride
        row = section(target, stride)
        h = dilate(section(f, stride, 1), stride, end) << 1
        assert dilate(row, stride, end) == multiply(h >> 1, kernel, end)
        series = change_variable(row, powers[:limit+1])
        degree, numerator, denominator = rational_degree(series, limit)
        assert end < (1 << (2*i-1))*(degree+1) + (1 << (3*i-1))

        # The numerator of U₂(P/Q), squared, in the w coordinate.
        product = multiply(numerator, denominator, 2*degree)
        derivative = sum(1 << (j-1) for j in indices(product) if j & 1)
        squared = product ^ (derivative << 1) ^ (derivative << 4)
        assert all(j % 2 == 0 for j in indices(squared))
        root = section(squared, 2)
        assert root.bit_length() <= degree + 2
        den = evaluate(denominator, powers)
        assert multiply(section(row, 2), den, limit//2) == (
            evaluate(root, powers) & ((1 << (limit//2 + 1))-1))
        h_next = dilate(section(f, 2*stride, 1), 2*stride, end) << 1
        left = dilate(evaluate(root, powers), 2*stride, end)
        right = dilate(evaluate(product, powers), stride, end)
        assert multiply(left, h, end) == multiply(right, h_next, end)


def small_aggregates(exponent, length):
    width = 1 << exponent
    limit = width*(3*length-1)
    w, _, f = theta(limit+1)
    powers = [1]
    for _ in range(limit):
        powers.append(multiply(w, powers[-1], limit))
    masks = [[t for t in range(length) if t % q == r]
             for q in MODULI[:3] for r in range(q-1)]
    masks.append(sorted(set(masks[0]) ^ set(masks[5])))
    results = []
    for labels in masks:
        if not labels:
            continue
        h_last = 2 + 3*max(labels)
        end = width*h_last
        kernel = sum(1 << (3*width*(max(labels)-t)) for t in labels)
        target = multiply(f >> 1, kernel, end)
        parity = 0
        for t in labels:
            n = 1 + width*(2 + 3*t)
            parity ^= sum(n % d == 0 for d in range(1, isqrt(n)+1)) & 1
        assert (target >> end) == parity
        series = change_variable(target, powers[:end+1])
        degree, _, _ = rational_degree(series, end)
        assert end <= 4*degree + 64
        if not results:
            assert impossible_height(series, end, degree-1)
            stage_checks(target, end, exponent, powers, f, kernel)
        results.append((end, degree))
    print(f"m={exponent} T={length} aggregates={len(results)} first (N,d)={results[0]}")


if __name__ == "__main__":
    final_masks()
    differential_check()
    hecke_check()
    small_aggregates(5, 16)
    small_aggregates(7, 8)
