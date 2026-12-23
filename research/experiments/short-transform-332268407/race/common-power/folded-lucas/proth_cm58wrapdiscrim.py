"""Log determinant responses of cyclic shifts and a deformed Fourier matrix."""

from cmath import exp as cexp
from math import exp, fsum, gcd, isqrt, pi, sin, sinh, sqrt
from time import process_time

from flint import arb, ctx, fmpz


def phase(k, n):
    return cexp(2j * pi * (k % n) / n)


def pulse(x):
    return (x / (2 * sinh(x / 2)))**2


def determinant_test(n):
    tau = 1 / sqrt(n)
    z = exp(-tau)
    terms = (z * phase(a * b, n) for a in range(n) for b in range(n))
    response = tau**2 * (sum(w / (1 - w)**2 for w in terms) / n - z / (1 - z)**2)
    expected = sum(int(fmpz(d).euler_phi()) / d * pulse(tau * d)
                   for d in range(2, n + 1) if n % d == 0)
    assert abs(response - expected) < 1e-8
    assert (response.real < 0.6) == bool(fmpz(n).is_prime())
    first = next(j for j in range(2, n + 1) if gcd(j, n) > 1)
    assert first == int(fmpz(n).factor()[0][0])
    return response.real


def semiprime_checks():
    primes = [p for p in range(3, 44, 2) if fmpz(p).is_prime()]
    cases = 0
    for j, p in enumerate(primes):
        for q in primes[j + 1:]:
            n = p * q
            log_det = sum(gcd(a, n) for a in range(n))
            assert log_det == (2*p - 1) * (2*q - 1)
            for error in range(-10, 11):
                observed = log_det + error
                center = (4*n + 1 - observed) // 2
                for total in range(center - 5, center + 6):
                    disc = total**2 - 4*n
                    if disc >= 0 and isqrt(disc)**2 == disc:
                        break
                assert total == p + q and isqrt(disc) == q - p
                cases += 1
    return cases


def pair_curvature(n, c, weights):
    """Differentiate the log of each chord in the Vandermonde product."""
    values = [sum(w * phase(c*j*j + a*j, n) for a, w in weights) for j in range(n)]
    return fsum(abs(values[i] - values[j])**2 / (4 * sin(pi * (i - j) / n)**2)
                for i in range(n) for j in range(i))


def collapsed(n, c, weights):
    inverse = pow(4*c, -1, n)

    def kernel(j):
        return 1 if j == 0 else -3 / ((n*n - 1) * sin(pi * j / n)**2)

    return sum(v * w.conjugate() * phase(inverse * (b*b - a*a), n)
               * kernel(2 * inverse * (a - b) % n)
               for a, v in weights for b, w in weights)


def limiting(weights):
    def kernel(delta):
        if delta == 0:
            return 1
        return 0 if delta % 2 else -12 / (pi * delta)**2

    return sum(v * w.conjugate() * kernel(a - b) for a, v in weights for b, w in weights)


def curvature_tests():
    single = multiple = limits = 0
    cases = (
        [(-1, 0.25), (0, 0.25), (2, 0.5)],
        [(-1, 0.25j), (0, 0.25), (2, -0.5)],
        [(-2, 0.5), (2, 0.5j)],
    )
    for n in range(5, 58, 2):
        for c in (1, 2, 3, 5, 7, 9, n):
            g = gcd(n, c)
            r = 4 % g
            exact = n * (n*n - g*g) / 12 + n * r * (g - r) / 2
            assert abs(exact - pair_curvature(n, c, [(4, 1)])) < 1e-7
            single += 1
        for c in (1, 3, 7):
            if gcd(c, n) != 1:
                continue
            for weights in cases:
                observed = pair_curvature(n, c, weights) * 12 / (n * (n*n - 1))
                assert abs(observed - collapsed(n, c, weights)) < 1e-9
                multiple += 1
                if c == 1 and n % 4 == 1 and n >= 9:
                    real = all(w.imag == 0 for _, w in weights)
                    bound = 96 / n**2 if real else 16 / n
                    assert abs(observed - limiting(weights)) < bound
                    limits += 1
    print("Single, mixed, limiting curvature comparisons", single, multiple, limits)


def bounds():
    e = arb(1).exp()
    assert e / (e - 1)**2 > arb(92) / 100
    assert (arb(-91)).exp() < arb(2)**-130
    m = 332_192_807
    scale = (m + 63) // 2
    assert 2 * scale == m + 63 and m - scale > 8
    print("Common scale exponent and normalized curvature error exponents",
          scale, 67 - m, 133 - 2*m)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    samples = [*range(3, 66, 2), 101, 105, 143, 221, 323]
    values = [determinant_test(n) for n in samples]
    print("Determinants, largest prime response, smallest composite response",
          len(values), max(v for v in values if v < 0.6), min(v for v in values if v > 0.6))
    print("Perturbed semiprime recoveries", semiprime_checks())
    curvature_tests()
    bounds()
    print("CPU seconds", round(process_time() - start, 4))
