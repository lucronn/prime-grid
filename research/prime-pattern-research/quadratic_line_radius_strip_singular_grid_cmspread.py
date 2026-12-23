"""Sharp polynomial degrees and controls for the five-witness mask transition."""

from collections import Counter
from time import process_time

from quadratic_line_radius_strip_singular_grid_cmdyadic import (
    certificate, delta, group, multiply, positions, ratios, square, step,
)


def spread(b):
    return sum(1 << (2*i) for i in positions(b))


def coefficients(h):
    width = 1 << h
    limit = 4*(width-1)**2//3
    mask = (1 << (limit+1))-1
    x = delta(limit)
    powers = [1]
    for _ in range(limit):
        powers.append(multiply(x, powers[-1], mask))
    # The quotient is much sparser in X than in t.
    coordinates = []
    for row in group(ratios(h, limit)):
        polynomial = 0
        while row:
            bit = row & -row
            row ^= powers[bit.bit_length()-1]
            polynomial ^= bit
        coordinates.append(polynomial)
    denominator = [square(c, mask) for c in coordinates]
    polynomials = []
    for b, polynomial in enumerate(coordinates):
        for j in range(b):
            polynomial ^= multiply(polynomials[j], denominator[b-j], mask)
        assert polynomial.bit_length()-1 == spread(b)
        if b:
            assert (polynomial >> (spread(b)-1) & 1) == (b % 4 == 3)
        polynomials.append(polynomial)
    return polynomials


def compare(coefficients):
    width = len(coefficients)
    mask = (1 << (spread(width-1)+1))-1
    stats = Counter()
    for b in range(1, width):
        first = 1 << (b.bit_length()-1)
        if first != b:
            predicted = multiply(coefficients[first], coefficients[b-first], mask)
            stats["product misses"] += coefficients[b] != predicted
            stats["block checks"] += 1
        for j in range(b+1):
            carry = bool(j & (b-j))
            assert (spread(j)+spread(b-j) < spread(b)) == carry
            stats["carry checks"] += 1
    initial = [1]+[0]*(width-1)
    for _ in range(3):
        initial = step(initial, coefficients, False)
        for b in range(0, width, 2):
            assert initial[b].bit_length()-1 == spread(b)//2
            stats["even step checks"] += 1
    weighted = step([2]+[0]*(width-1), coefficients, True)
    for b in range(1, width, 2):
        assert weighted[b].bit_length()-1 == 3*spread(b)
        stats["odd weighted checks"] += 1
    print("Width, total support, largest degree, checks", width,
          sum(c.bit_count() for c in coefficients), spread(width-1), dict(stats))


def mask_test(coefficients):
    bound = 1 << 12
    h = 5
    mask = (1 << (bound+1))-1
    width = 1 << h
    x = delta(bound) ^ delta(bound, 5)
    direct = [multiply(x, f, mask) for f in group(ratios(h, bound))]
    row = [2]+[0]*(width-1)
    truncated = row[:]
    top = [1 << spread(b) for b in range(width)]
    count = errors = 0
    for n in range(13):
        for b in range(width):
            result = direct[b] >> (1 << n) & 1
            assert result == row[b].bit_count() % 2
            errors += result != truncated[b].bit_count() % 2
            count += 1
        if n < 12:
            row = step(row, coefficients, True)
            truncated = step(truncated, top, True)
    print("Scalar checks, errors keeping only monic terms", count, errors)
    assert errors


def projected_degree(coeffs, h, k):
    width = 1 << h
    row = [2]+[0]*(width-1)
    for _ in range(2*k-1):
        row = step(row, coeffs, True)
    assert not any(row[:k])
    assert row[k:k+2] == [12, 40]
    row = step(row, coeffs, True)
    expected = width*width-3*spread(k)-3
    target = 1 << (2*k)
    mask = (1 << (target+1))-1
    numerator = delta(target) ^ delta(target, 5)
    direct = ratios(h, target)
    stats = Counter()
    for address in range(width):
        w = pow(5, address, 4*width)
        polynomial = 0
        for b, word in enumerate(row):
            if b & address == address:
                polynomial ^= word
        degree = polynomial.bit_length()-1
        result = multiply(numerator, direct[w], mask) >> target & 1
        assert polynomial.bit_count() % 2 == result
        if w % 8 == 1:
            assert degree == expected
            stats["selected degrees"] += 1
        else:
            stats["other degrees differ"] += degree != expected
        stats["ones"] += result
    print("Depth, K, predicted degree, checks", h, k, expected, dict(stats))


if __name__ == "__main__":
    previous = certificate()
    for h in (5, 6):
        start = process_time()
        values = coefficients(h)
        assert values[:len(previous)] == previous
        compare(values)
        if h == 5:
            mask_test(values)
            for depth in range(3, 6):
                projected_degree(values, depth, 6)
        previous = values
        print("Depth, CPU", h, round(process_time()-start, 6))
