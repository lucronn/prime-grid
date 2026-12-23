"""Compare direct Gaussian norm sums with the prime-power and CRT formulas."""

from cmath import exp
from functools import lru_cache
from math import gcd, pi, sqrt


@lru_cache(None)
def norm_solutions(modulus, target):
    return [(x, y) for x in range(modulus) for y in range(modulus)
            if (x * x + y * y - target) % modulus == 0]


@lru_cache(None)
def characters(modulus):
    return [exp(2j * pi * t / modulus) for t in range(modulus)]


def direct(modulus, target, a, b):
    roots = characters(modulus)
    return sum(roots[(a * x + b * y) % modulus] for x, y in norm_solutions(modulus, target))


@lru_cache(None)
def kloosterman(modulus, a, b):
    roots = characters(modulus)
    return sum(roots[(a * t + b * pow(t, -1, modulus)) % modulus]
               for t in range(modulus) if gcd(t, modulus) == 1)


def chi4(odd):
    return 2 - odd % 4


@lru_cache(None)
def odd_multiplicity(odd, reduced):
    """The exact number of odd lifts, including completely discarded primes."""
    count = odd // reduced
    remaining = odd
    for prime in range(3, odd + 1, 2):
        if remaining % prime:
            continue
        if reduced % prime:
            count = count // prime * (prime - chi4(prime))
        while remaining % prime == 0:
            remaining //= prime
    return count


def odd_sum(odd, target, a, b):
    common = gcd(odd, a, b)
    reduced = odd // common
    norm = (a // common) ** 2 + (b // common) ** 2
    argument = target * pow(4, -1, reduced) * norm % reduced
    return odd_multiplicity(odd, reduced) * chi4(reduced) * kloosterman(reduced, 1, argument)


def binary_sum(binary, target, a, b):
    common = gcd(binary, a, b)
    total = binary if common == binary else 0
    if a % binary == b % binary == binary // 2:
        total -= binary
    shift = 2
    while shift <= common and 2 * shift <= binary:
        modulus = 2 * binary // shift
        first = (modulus // 4 - target) % modulus
        second = -((a // shift) ** 2 + (b // shift) ** 2) % modulus
        total += shift * kloosterman(modulus, first, second)
        shift *= 2
    return total


def combined(modulus, target, a, b):
    binary = modulus & -modulus
    odd = modulus // binary
    common = gcd(a, b, modulus)
    s = gcd(binary, common)
    reduced = odd // (common // s)
    twist = target * (s * pow(2 * binary, -1, reduced)) ** 2 % reduced
    norm = (a // common) ** 2 + (b // common) ** 2
    kernel = kloosterman(reduced, 1, twist * norm % reduced)
    odd_part = odd_multiplicity(odd, reduced) * chi4(reduced) * kernel
    inverse = pow(odd, -1, binary)
    binary_part = binary_sum(binary, target, a * inverse, b * inverse)
    bound = 2**11 * common * sqrt(binary // s) * abs(kernel)
    return binary_part * odd_part, bound


def check_local(moduli, targets, formula):
    checked = 0
    for modulus in moduli:
        for target in targets:
            for a in range(modulus):
                for b in range(modulus):
                    expected = direct(modulus, target, a, b)
                    assert abs(expected - formula(modulus, target, a, b)) < 1e-7
                    checked += 1
    return checked


def check_combined():
    checked = 0
    masses = []
    for modulus in (24, 40, 72):
        binary = modulus & -modulus
        odd = modulus // binary
        for target in (1, 5):
            if gcd(modulus, target) != 1:
                continue
            mass = len(norm_solutions(modulus, target))
            assert mass == 2 * binary * odd_multiplicity(odd, 1)
            masses.append((modulus, target, mass))
            for a in range(modulus):
                for b in range(modulus):
                    expected = direct(modulus, target, a, b)
                    value, bound = combined(modulus, target, a, b)
                    assert abs(expected - value) < 1e-7
                    assert abs(expected) <= bound + 1e-7
                    checked += 1
    print("mixed moduli, targets, exact masses", masses)
    return checked


if __name__ == "__main__":
    print("odd", check_local((3, 5, 9, 15, 21, 25, 27, 35, 45), (1, 2), odd_sum))
    print("dyadic", check_local((2**e for e in range(1, 7)), (1, 3, 5, 7), binary_sum))
    print("combined", check_combined())
