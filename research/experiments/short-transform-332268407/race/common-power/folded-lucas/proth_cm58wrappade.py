"""Pooled Padé saturation, reciprocal coefficients and a CRT derivative check."""

from math import gcd, isqrt, prod
from time import process_time

from flint import arb, ctx, fmpq, fmpq_mat, fmpz, fmpz_poly

from proth_cm58wrapmoment import GROUPS, M, N, divisor_table, multiplier, parts, proth


def moments(lengths, m):
    """Moments of the sum of Lebesgue measures on [0, length]."""
    return [sum(length**j for length in lengths) / j for j in range(1, 2 * m + 1)]


def variational(mu, m):
    matrix = fmpq_mat([[mu[i + j] + mu[i + j + 1] for j in range(m)]
                       for i in range(m)])
    solution = matrix.solve(fmpq_mat([[mu[i]] for i in range(m)]))
    return sum(mu[i] * solution[i, 0] for i in range(m))


def diagonal(mu, m):
    """Independently match the Taylor coefficients through degree 2m."""
    series = [0] + [(-1)**j * value for j, value in enumerate(mu)]
    degrees = range(m + 1, 2 * m + 1)
    system = fmpq_mat([[series[j - i] for i in range(1, m + 1)] for j in degrees])
    solution = system.solve(fmpq_mat([[-series[j]] for j in degrees]))
    denominator = [1] + [solution[i, 0] for i in range(m)]
    numerator = [sum(denominator[i] * series[j - i] for i in range(j + 1))
                 for j in range(m + 1)]
    return sum(numerator) / sum(denominator)


def mapped_log(x, radius, scale, m):
    """Slit-plane Taylor sum for log(1+x/scale) using a common radius."""
    root = (1 + arb(x) / radius).sqrt()
    r = (root - 1) / (root + 1)
    cosine = 1 - fmpq(2 * radius, scale)
    previous, current = 1, cosine
    value = arb(0)
    for j in range(1, m + 1):
        value += 2 * (1 - current) * r**j / j
        previous, current = current, 2 * cosine * current - previous
    return value


def check_pade():
    count = 0
    for n in (9, 15, 45, 105, 225, 315):
        powers = [p**a for p, a in parts(n)]
        for t in (8, 64, 512):
            lengths = [fmpq(2**t - 1, q**2) for q in powers]
            for m in (1, 2, 4, 8):
                mu = moments(lengths, m)
                pooled = variational(mu, m)
                assert pooled == diagonal(mu, m)
                singles = [variational(moments([v], m), m) for v in lengths]
                cap = sum(fmpq(2, j) for j in range(1, m + 1))
                assert 0 < pooled <= sum(singles) and max(singles) < cap
                for q, length, value in zip(powers, lengths, singles, strict=True):
                    assert arb(value) < (1 + arb(length)).log()
                    mapped = mapped_log(2**t - 1, min(powers)**2, q**2, m)
                    assert mapped < (1 + arb(length)).log() and mapped < 2 * arb(4*m).log() + 2
                if n == 105 and m == 8:
                    true = sum((1 + arb(v)).log() for v in lengths)
                    print("n, t, m, true and Padé binary logs", n, t, m,
                          float(true / arb(2).log()), float(arb(pooled) / arb(2).log()))
                count += 1
    print("Exact Padé and quadrature comparisons", count)


def decode_derivative(derivative, labels, d):
    product = prod(labels)
    found = []
    for n in labels:
        assert gcd(product // n, n) == 1
        value = derivative * pow(product // n, -d, n**d) % n**d
        if value == 1:
            found.append(n)
    return found


def check_derivative():
    # Construct the pooled polynomial by the existing divisor scan.
    labels = [17, 25 * 7, 39, 41, 53, 59, 61, 67]
    d = 8
    poly = prod(divisor_table(n, d, full_powers=True) for n in labels)
    assert int(poly(1)) == prod(labels)**d
    found = decode_derivative(int(poly.derivative()(1)), labels, d)
    assert found == [n for n in labels if fmpz(n).is_prime()]
    print("Divisor-scan labels and primes", len(labels), len(found))


def check_reversed():
    for lo, indices in GROUPS.items():
        labels = [1 + (multiplier(i) << 67) for i in indices]
        t = 8 * (67 + lo - 4)
        colors = 1 << t
        local = [prod(fmpz_poly([p**(8*a) - 1, 1]) for p, a in parts(n)) for n in labels]
        full = prod(local)
        expected = [n for n in labels if proth(n)]
        assert decode_derivative(int(full.derivative()(1)), labels, 8) == expected
        for n, poly in zip(labels, local, strict=True):
            if poly.degree() == 2:
                power_sum = int(poly.derivative()(1))
                root = isqrt(power_sum**2 - 4 * n**8)
                q = (power_sum + root) // 2
                for _ in range(3):
                    q = isqrt(q)
                assert 1 < q < n and n % q == 0
        max_error = arb(0)
        for mask in range(1, 1 << len(labels)):
            block = [j for j in range(len(labels)) if mask >> j & 1]
            poly = prod(local[j] for j in block)
            h = sum(labels[j] in expected for j in block)
            degree = poly.degree()
            assert (int(poly[degree - 1]) > colors) == bool(h)
            leading = sum(poly[degree - j] * colors**(degree - j) for j in range(h + 1))
            omitted = poly(colors) - leading
            error = (arb(omitted) / arb(leading)).log1p() / arb(2).log()
            assert error < arb(2)**-30
            max_error = max(max_error, error)
        print("Band, subsets, largest reversed log error", lo, (1 << len(labels)) - 1,
              float(max_error))


def bounds():
    log_two = arb(2).log()
    component = 4 * (M + 28) - 104
    assert component == 1_328_771_236
    assert 2 * 664_385_611 + 2 / log_two < component - 11
    assert 2 * 664_385_609 + 4 + 2 / log_two < component - 11
    assert 2 * N < 2**25 and arb(2)**-31 / log_two < arb(2)**-30
    print("Minimum composite component, prime-free mass ceiling", component, 2 * N / 2**56)


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 384
    start = process_time()
    check_pade()
    check_derivative()
    check_reversed()
    bounds()
    print("CPU seconds", round(process_time() - start, 4))
