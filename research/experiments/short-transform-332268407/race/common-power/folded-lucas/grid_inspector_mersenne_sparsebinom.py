"""Dyadic lifted tests, weighted projections and a signed binomial Lucas test."""

import resource
from math import comb, factorial, perm
from time import process_time

import gmpy2
from flint import fmpz


def lifted_rows():
    checked = 0
    failures = {}
    for p in range(3, 32, 2):
        if not fmpz(p).is_prime():
            continue
        n = 2**p - 1
        for j in range(1, (p + 1) // 2 + 1):
            k = 1 << j
            value = gmpy2.bincoef(n + 1, k)
            assert value % n == 0
            ok = (k * (k - 1) * value - n * (n + 1)) % (n * n) == 0
            if not ok:
                failures.setdefault(p, j)
            checked += 1
        assert (p not in failures) == bool(fmpz(n).is_prime())
    print("Lifted indices and first misses by exponent", checked, failures)


def lucas(p, modulus=None):
    s = 4
    for _ in range(p - 2):
        s = s * s - 2
        if modulus is not None:
            s %= modulus
    return s


def exact_row(top):
    values = [1]
    for k in range(1, top + 1):
        values.append(values[-1] * (top - k + 1) // k)
    assert values[top // 2] == comb(top, top // 2)
    return values


def signed_sum(row):
    center = len(row) // 2
    return sum(
        (-1 if (k - center) % 12 else 1) * row[k]
        for k in range(center % 6, len(row), 6)
    )


def direct_checks():
    moments = 0
    nonzero = 0
    for p in (3, 5, 7, 11, 13):
        n = 2**p - 1
        m = (n + 1) // 2
        row = exact_row(n + 1)
        s = lucas(p)
        assert 3 * signed_sum(row) == s * s - 2 + 2**m
        assert 3 * signed_sum(exact_row(m)) == s + 2 ** (m // 2)
        residual = [
            (k * (k - 1) * row[k] // (n * (n + 1)) - (-1) ** k) % n
            for k in range(2, n + 2)
        ]
        for z in (1, -2, -(n + 1) // 2, 2, 3):
            inverse = pow(1 + z, -1, n)
            terms = [r * pow(z, a, n) % n for a, r in enumerate(residual)]
            value = ((1 + z) ** n - 1 - z**n) * inverse % n
            if z in (1, -2, -(n + 1) // 2):
                assert value == 0
            for t in (0, 1, 3, 5, 9, 24):
                observed = sum(perm(a, t) * c for a, c in enumerate(terms)) % n
                predicted = factorial(t) * pow(-z * inverse, t, n) * value % n
                assert observed == predicted
                moments += 1
                nonzero += bool(observed)
    print("Direct moment comparisons, nonzero values", moments, nonzero)


def folded_power(p, n):
    """Repeated cyclic convolution modulo X^12 - 1, retaining all classes."""
    row = [1, 1] + [0] * 10
    for _ in range(p):
        square = [0] * 12
        for i, a in enumerate(row):
            for j, b in enumerate(row):
                square[(i + j) % 12] += a * b
        row = [c % n for c in square]
    return row


def folded_checks():
    primes = composites = euler_misses = 0
    for p in range(3, 258, 2):
        if not fmpz(p).is_prime():
            continue
        n = 2**p - 1
        row = folded_power(p, n)
        is_prime = bool(fmpz(n).is_prime())
        primes += is_prime
        composites += not is_prime
        difference = (row[4] - row[10]) % n
        assert (3 * difference - lucas(p, n) ** 2) % n == 0
        assert (difference == 0) == is_prime
        if p <= 13:
            exact = exact_row(n + 1)
            assert row == [sum(exact[j::12]) % n for j in range(12)]
        for k in (0, 1, n, n + 1):
            row[k % 12] -= 1
        for d in (1, 2, 3, 4, 6):
            passes = all(sum(row[a::d]) % n == 0 for a in range(d))
            if d == 6:
                assert passes == (pow(3, (n - 1) // 2, n) == n - 1)
                euler_misses += not passes
            else:
                assert passes
    print(
        "Folded primes, composites, period-six misses", primes, composites, euler_misses
    )


def main():
    resource.setrlimit(resource.RLIMIT_CPU, (4, 5))
    started = process_time()
    lifted_rows()
    direct_checks()
    folded_checks()
    p = 334_424_399
    assert fmpz(p).is_prime()
    print("Target maximum j and Lucas steps", (p + 1) // 2, p - 2)
    print("CPU seconds", process_time() - started)


if __name__ == "__main__":
    main()
