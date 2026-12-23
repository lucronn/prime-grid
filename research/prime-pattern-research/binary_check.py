"""Independent cross-check of binary_results.json. Uses no binary_rank code."""

from fractions import Fraction
import json
from math import isqrt, lcm
from pathlib import Path
import random


def passes_strong_tests(value):
    """Secondary check only. The main experiment proves positives separately."""
    odd = value - 1
    while odd % 2 == 0:
        odd //= 2
    for base in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        power = odd
        residue = pow(base, odd, value)
        if residue == 1:
            continue
        while power < value - 1 and residue != value - 1:
            power *= 2
            residue = residue**2 % value
        if power == value - 1:
            return False
    return True


def vector(k, n):
    digits = bin(k)[2:]

    def distance(other):
        return sum(a != b for a, b in zip(digits, other))

    return (digits.count("1"), distance(digits[1:]), distance(digits[::-1]),
            distance(digits[3:] + digits[:3]), distance(digits[5:] + digits[:5]),
            sum(a == b == "1" for a, b in zip(digits, f"{n:019b}")))


def centered_product(x, y):
    return sum(a*b for a, b in zip(x, y)) - Fraction(sum(x) * sum(y), len(x))


def verify():
    reference = json.loads(Path(__file__).with_name("binary_results.json").read_text())
    multipliers = list(range(262145, 524288, 2))
    random.Random(20261216).shuffle(multipliers)
    primes = [p for p in range(3, 998, 2) if all(p % d for d in range(2, isqrt(p) + 1))]
    covariance = [0] * 6
    variance = [0] * 6
    for key, sign in (("training", 1), ("primary", 1), ("transfer", -1)):
        for block in reference[key]["blocks"]:
            n = block["n"]
            sample = multipliers[(n - 19)*4096 : (n - 18)*4096]
            # Solve for forbidden k directly instead of factoring each candidate.
            forbidden = [(p, (-sign * pow(2, -n, p)) % p) for p in primes]
            ks = [k for k in sample if all(k % p != r for p, r in forbidden if p <= 97)]
            labels = [passes_strong_tests(k * 2**n + sign) for k in ks]
            if (len(ks), sum(labels)) != (block["survivors"], block["primes"]):
                raise ValueError(f"Pool mismatch at {n}")
            features = [vector(k, n) for k in ks]
            if key == "training":
                for j, column in enumerate(zip(*features)):
                    covariance[j] += centered_product(column, labels)
                    variance[j] += centered_product(column, column)
                continue

            # Rational coefficients with one common denominator preserve exact ties.
            slopes = [c / v for c, v in zip(covariance, variance)]
            scale = lcm(*(s.denominator for s in slopes))
            weights = [int(s * scale) for s in slopes]
            scores = [sum(a*b for a, b in zip(row, weights)) for row in features]
            q = len(ks) // 10
            ranked = sorted(range(len(ks)), key=scores.__getitem__, reverse=True)
            deeper = [y for k, y in zip(ks, labels) if all(k % p != r for p, r in forbidden)]
            actual = (q, sum(labels[:q]), len(deeper), sum(deeper[:q]),
                      sum(labels[i] for i in ranked[:q]))
            expected = tuple(block[s] for s in ("quota", "random", "survivors997",
                                                "sieve997", "binary"))
            if actual != expected:
                raise ValueError(f"Ranking mismatch at {n}: {actual} vs {expected}")
        print(f"{key} counts agree")


if __name__ == "__main__":
    verify()
