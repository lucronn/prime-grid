"""Integer bounds for the short squareclass-relation certificate."""

from math import isqrt
from json import dumps

M = 332_192_808
K = 9_400_000
EXTRA = 100_000
WIDTH = 28


def certificate():
    # Every prime beyond the square root of 2^28 has fewer than p
    # representatives of any residue in the full multiplier interval.
    first = 1 + (1 << (WIDTH // 2))
    primes = [p for p in range(first, EXTRA + 1)
              if all(p % d for d in range(2, isqrt(p) + 1))]
    lcm_degree = 1 + sum(p - 1 for p in primes)
    assert lcm_degree >= 1 << WIDTH
    assert min(primes) * (min(primes) - 1) > 1 << WIDTH
    assert (K + 2).bit_length() + 33 * K + 2 < M
    bound = (K + 2).bit_length() + 4 * K + 31 * (K + EXTRA) + 2
    assert bound < M
    return {
        "m": M, "maximum_terms": 2 * K, "extra_coefficients": EXTRA,
        "primes": len(primes), "lcm_degree": lcm_degree,
        "coefficient_exponent_bound": bound, "margin_bits": M - bound,
    }


if __name__ == "__main__":
    print(dumps(certificate(), indent=2))
