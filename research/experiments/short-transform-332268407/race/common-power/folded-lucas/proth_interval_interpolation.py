"""Check the degree limits on interpolating the ternary interval screen."""

from collections import Counter
from itertools import combinations, product
from math import comb, lcm, prod

from flint import fmpz

from proth_binary_interval import COUNT, offset
from proth_interval_trits import jump


def differences(values):
    """Newton coefficients mod 3 via Lucas on each digit of the row number."""
    size = 1
    while size < len(values):
        size *= 3
    data = list(values) + [0] * (size - len(values))
    stride = 1
    while stride < size:
        for first in range(0, size, 3 * stride):
            for i in range(first, first + stride):
                x, y, z = data[i], data[i + stride], data[i + 2 * stride]
                data[i + stride] = (y - x) % 3
                data[i + 2 * stride] = (x + y + z) % 3
        stride *= 3
    return data[:len(values)]


def degree(values):
    return max((i for i, x in enumerate(differences(values)) if x), default=-1)


def translated_checks():
    y = 17600
    tests = literal = 0
    for digits, k in ((1, 2), (1, 5), (2, 3), (2, 5), (3, 4), (4, 5), (3, 7)):
        q = 3**digits
        index = (q - 1) * 3**k
        modulus = q * 3**k
        period = modulus // 3
        inv_c = pow(3*q - 1, -1, modulus)
        aggregate = [0] * period
        for label in range(8):
            u = 2 + 3*label
            values = []
            for t in range(period):
                a = offset(label + t)
                ratio = u*a * pow(y + a, -1, modulus) % modulus
                w = (ratio - 1) % q
                alpha = (ratio - w*inv_c) % modulus
                hit = int(alpha >= index)
                if modulus <= 243:
                    assert comb(alpha, index) % 3 == hit
                    literal += 1
                values.append(hit)
                aggregate[t] = (aggregate[t] + hit) % 3
            assert degree(values) == index // 3
            assert differences(values)[index // 3] == 1
            tests += 1
        coefficients = differences(aggregate)
        assert degree(aggregate) == index // 3
        assert coefficients[index // 3] == 8 % 3
        if period <= 243:
            row = aggregate
            for x in coefficients:
                assert row[0] == x
                row = [(v - u) % 3 for u, v in zip(row, row[1:])]
    print("Translated functions, aggregates, literal binomials", tests, 7, literal)


def block_length(size):
    block = 1
    while 3*block <= size:
        block *= 3
    return block


def trits(n):
    while n:
        n, digit = divmod(n, 3)
        yield digit


def active_weights(size):
    """Nonzero coefficients for the sum of the first size Newton rows."""
    choices = [range(d + 1) for d in trits(size)]
    for digits in product(*choices):
        index = sum(v * 3**i for i, v in enumerate(digits))
        if index:
            yield index - 1, prod(comb(d, v) for d, v in zip(trits(size), digits)) % 3


def aggregate_cost():
    weights = list(active_weights(COUNT))
    terms = sum(prod(d + 1 for d in trits(r)) for r, _ in weights)
    assert (len(weights), terms) == (1295, 37979442)
    print("Active count weights, terms before reuse", len(weights), terms)


def sparse_checks():
    tests = 0
    for size in (3, 5, 8, 9, 16, 26, 27, 32, 64):
        best = size
        for weight in (1, 2):
            for support in combinations(range(size), weight):
                values = [int(i in support) for i in range(size)]
                best = min(best, degree(values))
                tests += 1
        assert best == block_length(size) - 1
    print("Sparse support checks", tests)
    block = block_length(COUNT)
    assert block == 3**14 and block < COUNT < 2*block
    print("Full interval, minimum degree, interpolation ratio", COUNT,
          block - 1, COUNT / block)
    # Bit bound on cleared divided differences for c < 3^50.
    assert 3**50 < 2**80
    bits = 24 + 80 + 23*COUNT + 332192842*COUNT
    assert 2*bits < 3 * 2**51
    print("Upper bound on cleared numerator bits", bits)


def scaled_checks():
    histogram = Counter()
    checked = 0
    for size in (5, 8, 16, 32, 64):
        labels = range(size)
        h = lcm(25, *(offset(j) for j in labels))
        for m in range(h.bit_length(), h.bit_length() + 18):
            y = h << m
            if y % 3 != 2:
                continue
            values = []
            for j in labels:
                n = 1 + y // offset(j)
                word, _, error = jump(n, 2, 24, y//2)
                hit = int(word == 3**24 - 1)
                assert hit == (error == 0) == bool(fmpz(n).is_prime())
                values.append(hit)
                checked += 1
            histogram[sum(values)] += 1
            coeffs = differences(values)
            assert sum(coeffs[r] * w for r, w in active_weights(size)) % 3 == sum(values) % 3
            if sum(values) in (1, 2):
                assert degree(values) >= block_length(size) - 1
    print("Scaled labels and hit histogram", checked, sorted(histogram.items()))


if __name__ == "__main__":
    translated_checks()
    aggregate_cost()
    sparse_checks()
    scaled_checks()
