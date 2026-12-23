"""Check a square-root lift of the two-root construction and its conductor ceiling."""

from math import gcd, isqrt
from time import process_time

from flint import fmpz, fmpz_poly


def linear_root(left, right, n):
    """Find a common root with unit pivots, without assuming that n is prime."""
    x = fmpz_poly([0, 1])
    while right.degree() > 1:
        inverse = pow(int(right[right.degree()]), -1, n)
        while left.degree() >= right.degree():
            coefficient = int(left[left.degree()]) * inverse % n
            left -= coefficient * x ** (left.degree() - right.degree()) * right
            left = fmpz_poly([int(a) % n for a in left])
        left, right = right, left
    assert right.degree() == 1
    return -int(right[0]) * pow(int(right[1]), -1, n) % n


def construct():
    x = fmpz_poly([0, 1])
    cyclo = x**8 - x**4 + 1
    trace = (x + x**23) % cyclo
    shift = x**5
    numerator = (2 - 3 * trace * shift - shift**3) % cyclo
    denominator = (trace + 3 * shift**2) % cyclo
    condition = (numerator**2 - trace * denominator**2) % cyclo
    raw = abs(int(cyclo.resultant(condition)))
    n = raw
    while n > 1 and n % 3 == 0:
        n //= 3
    z = linear_root(cyclo, condition, n)
    b = int(numerator(z)) * pow(int(denominator(z)), -1, n) % n
    minimum = 1 + 3 * 24**2
    assert (1 + 3 * 12**2) ** 2 < n < minimum**2 and gcd(n, 6) == 1
    assert cyclo(z) % n == 0 and (b * b - z - pow(z, -1, n)) % n == 0
    assert pow(b + pow(z, 5, n), 3, n) == 2
    return raw, n, z, b, minimum


def sparse_hit():
    p, period, offset, z = 5209, 217, 59, 1828
    assert fmpz(p).is_prime() and gcd(period, 6) == 1
    assert pow(2, period, p) == 1
    assert (z**8 - z**4 + 1) % p == 0
    assert pow(pow(2, offset, p) - z, 3, p) == 2
    print("Fixed divisor on one exponent progression", p, period, offset)


def residue_check(limit):
    """Check all eight choices of primitive root against direct form enumeration."""
    forms = {
        x * x + 48 * y * y: y
        for y in range(1, isqrt(limit // 48) + 1)
        for x in range(1, isqrt(limit - 48 * y * y) + 1)
    }
    tested = squares = both = 0
    for q in range(25, limit + 1, 24):
        if not fmpz(q).is_prime():
            continue
        y = forms[q]
        z = next(
            pow(base, (q - 1) // 24, q)
            for base in range(2, q)
            if pow(base, (q - 1) // 2, q) != 1 and pow(base, (q - 1) // 3, q) != 1
        )
        for j in (1, 5, 7, 11, 13, 17, 19, 23):
            trace = pow(z, j, q) + pow(z, 24 - j, q)
            square = pow(trace, (q - 1) // 2, q) == 1
            assert square == (y % 2 == 0)
        cube = pow(2, (q - 1) // 3, q) == 1
        assert cube == (y % 3 == 0)
        tested += 1
        squares += square
        both += square and cube
    print("Primes congruent to one mod 24, squares, both", tested, squares, both)


def kernel_check():
    """Check the orders of the two generators in growing projective groups."""
    for p, start in ((2, 2), (3, 1)):
        for depth in range(1, 81):
            modulus = p ** (start + depth)
            u, v = 1, p**start
            for k in range(depth):
                power = p ** (start + k)
                assert gcd(u, p) == 1 and gcd(v, modulus) == power
                if p == 2:
                    u, v = (u * u - 3 * v * v) % modulus, 2 * u * v % modulus
                else:
                    u, v = (
                        u * (u * u - 9 * v * v) % modulus,
                        3 * v * (u * u - v * v) % modulus,
                    )
            assert v == 0 and gcd(u, p) == 1
    print("Kernel orders checked", 160)


if __name__ == "__main__":
    start = process_time()
    result = construct()
    print(
        "Norm, label, roots, divisor minimum, CPU seconds",
        *result,
        process_time() - start,
    )
    assert fmpz(result[1]).is_prime()
    sparse_hit()
    kernel_check()
    residue_check(1_000_000)
