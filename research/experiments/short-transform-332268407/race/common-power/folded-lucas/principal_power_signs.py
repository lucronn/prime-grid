"""Exact distributions of four early-power Jacobi signs and collision bounds."""

from fractions import Fraction
from itertools import product
from math import comb, gcd, isqrt, prod

import numpy as np
from flint import fmpz


DEPTH = 4
WORD_COUNT = 16


def local_histogram(prime):
    """Count ordered image pairs. Ternary digits encode 0, +1 and -1."""
    assert all(prime % d for d in range(2, isqrt(prime) + 1))
    units = np.arange(1, prime, dtype=np.int64)
    symbols = np.full(prime, 2, dtype=np.int32)
    symbols[0] = 0
    symbols[units**2 % prime] = 1

    powers = units
    for _ in range(DEPTH):
        powers = powers**2 % prime
    image = np.unique(powers)
    assert len(image) == (prime - 1) // gcd(2**DEPTH, prime - 1)

    # All differences lie in (-prime, prime). Negative indices wrap modulo prime.
    first = symbols[image - 1] + 3 * symbols[image - 3]
    second = 9 * symbols[image - 5]
    histogram = np.zeros(81, dtype=np.int64)
    for start in range(0, len(image), 48):
        rows = slice(start, start + 48)
        difference = symbols[image[rows, None] - image[None, :]]
        words = first[rows, None] + second[None, :] + 27 * difference
        histogram += np.bincount(words.ravel(), minlength=81)
    assert histogram.sum() == len(image)**2
    return histogram


def combine(left, right):
    """Jacobi signs multiply digitwise, with -1 encoded as 2 modulo 3."""
    result = np.zeros(81, dtype=np.int64)
    for a, b in product(np.flatnonzero(left), np.flatnonzero(right)):
        word = 0
        for place in (1, 3, 9, 27):
            digit = ((a // place) % 3) * ((b // place) % 3) % 3
            word += place * digit
        result[word] += left[a] * right[b]
    assert result.sum() == left.sum() * right.sum()
    return result


def direct_control():
    """Check the CRT convolution against FLINT on a small composite."""
    modulus = 41 * 47
    image = {pow(x, 2**DEPTH, modulus) for x in range(modulus) if gcd(x, modulus) == 1}
    symbols = [int(fmpz(x).jacobi(modulus)) % 3 for x in range(modulus)]
    counts = np.zeros(81, dtype=np.int64)
    for x, y in product(image, repeat=2):
        values = (x - 1, x - 3, y - 5, x - y)
        word = sum(3**i * symbols[v % modulus] for i, v in enumerate(values))
        counts[word] += 1
    assert np.array_equal(counts, combine(local_histogram(41), local_histogram(47)))
    print("Direct Jacobi check, image pairs", counts.sum())


def sign_probabilities(histogram):
    """Randomize every zero independently, with integer weight 16 per pair."""
    weights = [0] * WORD_COUNT
    for index, count in enumerate(histogram):
        digits = [(index // 3**bit) % 3 for bit in range(4)]
        observed = sum(1 << bit for bit, digit in enumerate(digits) if digit)
        negative = sum(1 << bit for bit, digit in enumerate(digits) if digit == 2)
        for word in range(WORD_COUNT):
            if word & observed == negative:
                weights[word] += int(count) * 2**observed.bit_count()
    assert sum(weights) == WORD_COUNT * int(histogram.sum())
    return [Fraction(weight, sum(weights)) for weight in weights]


def total_variation(left, right):
    return sum(abs(a - b) for a, b in zip(left, right, strict=True)) / 2


def distribution(factors):
    counts = local_histogram(factors[0])
    for prime in factors[1:]:
        counts = combine(counts, local_histogram(prime))
    sizes = [(q - 1) // gcd(2**DEPTH, q - 1) for q in factors]
    # A zero fourth digit means gcd(x - y, N) > 1, including x = y.
    collision = Fraction(int(counts[:27].sum()), int(counts.sum()))
    assert collision == 1 - prod(Fraction(h - 1, h) for h in sizes)
    probs = sign_probabilities(counts)
    uniform = [Fraction(1, WORD_COUNT)] * WORD_COUNT
    print("N", prod(factors), "image pairs", counts.sum(),
          "collision", collision, "TV to uniform", float(total_variation(probs, uniform)))
    return probs


def bounds():
    # Evaluate decreasing bounds at q's lower endpoint, a perfect square.
    queries = 3000
    q = 2**10000
    d = 2**3000
    numerator = (queries * d - 1) * isqrt(q) + 1 + comb(queries, 2) * d
    affine_tv = Fraction(numerator * 2**(queries // 2 - 1), q - 1)
    assert affine_tv < Fraction(1, 2**489)

    q = 2**13000
    degree = queries * 2**3019
    numerator = (degree - 1) * isqrt(q) + 1 + 2 * degree**2 + degree
    adaptive_tv = Fraction(numerator * 2**(queries - 1), q - 1)
    assert adaptive_tv < Fraction(1, 2**470)
    print("TV bounds checked for affine and adaptive observations")

    b = 34
    pi_upper = Fraction(355, 113)
    pair = (Fraction(b - 1, 2) + pi_upper**2 / 4) / 2**b
    union = comb(3019, 2) * pair
    assert pair < Fraction(110405, 10**14)
    assert union < Fraction(503, 100000)
    print("Model upper bounds, one comparison", float(pair), "all pairs", float(union))


if __name__ == "__main__":
    direct_control()
    prime_law = distribution((65537,))
    composite_law = distribution((8191, 127))
    distance = total_variation(prime_law, composite_law)
    print("TV between laws", distance, float(distance))
    print("Optimal equal-prior accuracy", float((1 + distance) / 2))
    bounds()
