"""Exact controls for the Lambert expansion of Mersenne divisor sums."""

from fractions import Fraction
from math import isqrt


LIMIT = 36


def divisors_from_factorization(value):
    """Generate all divisors by adjoining one prime power at a time."""
    divisors = [1]
    factor = 3
    while factor * factor <= value:
        if value % factor == 0:
            previous = divisors.copy()
            power = 1
            while value % factor == 0:
                value //= factor
                power *= factor
                divisors.extend(d * power for d in previous)
        factor += 2
    if value > 1:
        divisors += [d * value for d in divisors]
    return divisors


def order_of_two(divisor):
    if divisor == 1:
        return 1
    residue = 1
    for exponent in range(1, LIMIT + 1):
        residue = 2 * residue % divisor
        if residue == 1:
            return exponent
    raise AssertionError(f"Missing order for {divisor}")


def lambert_weights():
    divisors = set()
    for n in range(1, LIMIT + 1):
        divisors.update(divisors_from_factorization((1 << n) - 1))

    weights = [Fraction()] * (LIMIT + 1)
    for divisor in divisors:
        order = order_of_two(divisor)
        weights[order] += Fraction(1, divisor)
    print(f"{len(divisors)} distinct odd divisors through order {LIMIT}")
    return weights


def direct_sigma_and_count(value):
    total = 0
    count = 0
    for small in range(1, isqrt(value) + 1, 2):
        if value % small == 0:
            large = value // small
            total += small
            count += 1
            if small != large:
                total += large
                count += 1
    return total, count


def check_coefficients(weights):
    coefficients = [Fraction()] * (LIMIT + 1)
    for h in range(1, LIMIT + 1):
        for n in range(h, LIMIT + 1, h):
            coefficients[n] += weights[h]

    primes = []
    for n in range(1, LIMIT + 1):
        value = (1 << n) - 1
        sigma, count = direct_sigma_and_count(value)
        assert coefficients[n] == Fraction(sigma, value)
        scaled = coefficients[n] * (1 - Fraction(1, 1 << n))
        assert scaled == Fraction(sigma, 1 << n)
        assert (scaled == 1) == (count == 2)
        if count == 2:
            primes.append(n)
        if n in (11, 13, 23):
            print(f"n={n}, sigma={sigma}, bit 4={(sigma >> 4) & 1}")
    print(f"Exact coefficients checked: {LIMIT}. Exponents with prime M_n: {primes}")


def check_radial_bounds(weights):
    assert weights[11] == Fraction(113, 2047)
    print(f"root order, lower bound through order {LIMIT}, rounded down")
    for t in range(1, LIMIT // 2 + 1):
        lower = sum(weights[h] / h for h in range(t, LIMIT + 1, t))
        first = Fraction(1, t * ((1 << t) - 1))
        second = Fraction(1, 2 * t * ((1 << t) + 1))
        assert lower >= first + second
        if t in (1, 2, 3, 5, 11, 17):
            units = lower * 10**9 // 1
            print(f"{t:2d} {units // 10**9}.{units % 10**9:09d}")


if __name__ == "__main__":
    weights = lambert_weights()
    check_coefficients(weights)
    check_radial_bounds(weights)
