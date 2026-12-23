"""Check one sparse-root bound, a small resultant and the grid counterexample."""
from fractions import Fraction
from math import isqrt

M = 332_192_810
H = (1 << 360) - 1


def prime(n):
    return all(n % p for p in range(2, isqrt(n) + 1))


def square(a):
    out = [0] * (2 * len(a) - 1)
    for j, x in enumerate(a):
        for k, y in enumerate(a):
            out[j + k] += x * y
    return out


def norm_step(poly):
    """Product at z and -z, expressed as a polynomial in z squared."""
    result = square(poly[::2])
    for j, c in enumerate(square(poly[1::2])):
        result[j + 1] -= c
    return result


def reduced():
    m, h = 10, 4
    d = next(x for x in range(7, 1024, 6)
             if H % x == 0 and prime(1 + (x << m)))
    n = 1 + (d << m)
    root = pow(3, (n - 1) // 8, n)
    assert pow(root, 4, n) == n - 1
    a = [0] * (h + 1)
    error = 0
    mass = 0
    for e in range(m + 1):
        c = root >> m if e == m else (root >> e) & 1
        if c:
            j = (h * e + m // 2) // m
            error = max(error, abs(h * e - m * j))
            mass += c
            a[j] += c << e
    assert sum(a) == root
    poly = square(square(a))
    poly[0] += 1
    while not poly[-1]:
        poly.pop()
    degree = len(poly) - 1
    product = norm_step(norm_step(poly))
    normalized = Fraction(0)
    for c in reversed(product):
        normalized = normalized * Fraction(-1, n - 1) + c
    normalized *= d**degree
    assert normalized and normalized.numerator % n == 0
    assert (1 << (4 * error)) % normalized.denominator == 0
    upper = d**degree * (2 * mass**4)**h * (1 << (8 * error))
    assert abs(normalized.numerator) <= upper
    print("Small n, d, root, error, mass, normalized norm",
          n, d, root, error, mass, normalized)


def large():
    constant = 1 + 4 * (460 + 353)
    arbitrary = 8 * M // 10 + 20_000 * constant
    aligned = 100_000 * (constant + 8)
    assert max(arbitrary, aligned) < M
    print("Ceilings on numerator bits", arbitrary, aligned)
    d = 1_934_255_625_131_953_123
    q = 4 * 332_966_099 + 3
    assert H % d == 0 and d % 3 == 1 and prime(q) and q % 4 == 3
    assert (1 + d * pow(2, M, q)) % q == 0
    root = d * pow(2, M // 2, q) % q
    assert (root**2 + d) % q == 0
    assert pow(q - 1, (q - 1) // 2, q) == q - 1
    print("Composite divisor, square root of -d at that divisor", q, root)


if __name__ == "__main__":
    reduced()
    large()
