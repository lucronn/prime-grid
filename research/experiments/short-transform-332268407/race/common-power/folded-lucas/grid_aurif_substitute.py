"""Check the exact monomial factor degrees in the Aurifeuillean grid."""

from collections import Counter
from math import gcd
from time import process_time

from flint import ctx, fmpz_poly


def f(x):
    return 25 * x**4 + 25 * x**3 + 15 * x**2 + 5 * x + 1


def without_fives(n):
    while n % 5 == 0:
        n //= 5
    return n


def degrees(a, b, d):
    g = without_fives(gcd(a, 2 * b + 1, d))
    expected = []
    for t in range(1, g + 1):
        if g % t == 0:
            phi = sum(gcd(i, t) == 1 for i in range(1, t + 1))
            expected.append(4 * (d // g) * phi)
    return sorted(expected)


def check_polynomials():
    x = fmpz_poly([0, 1])
    counts = Counter()
    for a, b in [(0, 0), (0, 1), (0, 2), (1, 1), (2, 1), (3, 1),
                 (5, 2), (6, 4), (7, 3), (9, 4), (15, 7), (21, 10)]:
        for d in (1, 2, 3, 4, 5, 6, 7, 9, 10, 12, 15, 18, 21, 25, 27):
            expected = degrees(a, b, d)
            for sign in (-1, 1):
                poly = f(sign * 2**a * 5**b * x**d)
                unit, factors = poly.factor()
                assert unit == 1 and all(e == 1 for _, e in factors)
                actual = sorted(h.degree() for h, _ in factors)
                assert actual == expected, (a, b, d, sign, actual, expected)
                counts[len(actual)] += 1
    print("Polynomials by number of irreducible factors", dict(sorted(counts.items())))


def check_points():
    examples = 0
    for a in range(65):
        for b in range(33):
            g = without_fives(gcd(a, 2 * b + 1))
            assert without_fives(gcd(625 * a, 2 * (625 * b + 312) + 1)) == g
            if g == 1:
                continue
            x = 2**a * 5**b
            y = 2**(a // g) * 5**(((2 * b + 1) // g - 1) // 2)
            assert x == 5**((g - 1) // 2) * y**g
            character = 1 if g % 5 in (1, 4) else -1
            for sign in (-1, 1):
                n = f(sign * x)
                divisor = f(sign * character * y)
                assert 1 < divisor < n and n % divisor == 0
                examples += 1
    print("Signed proper-divisor examples", examples)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    started = process_time()
    check_polynomials()
    check_points()
    print("CPU seconds", round(process_time() - started, 3))
