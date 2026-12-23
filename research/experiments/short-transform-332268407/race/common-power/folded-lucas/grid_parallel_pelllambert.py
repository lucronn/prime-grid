"""Bound Lambert convergents and check the signed roundings on the ternary grid."""

from collections import Counter
from math import comb, factorial, prod
from time import process_time

from flint import arb, ctx, fmpq, fmpq_poly, fmpq_series, fmpz

from grid_parallel_pellcode import T, nearest
from grid_parallel_pellternary import S, first_from_rounded


def target_bounds():
    """Keep the actual index symbolic. Only its logarithm is needed."""
    log_index = S + T * arb(3).log() / arb(2).log()
    h = 438_557_963
    assert h < log_index < h + 1
    failure = 877_115_919
    success = 877_115_958
    assert 2 * (h - 1) - 4 == failure + 1
    assert 2 * (h + 1) - 3 + 32 == success - 1
    assert 3 * success < 2**32
    # n/success > 2^40, dwarfing the normalizing exponents in both roundings.
    assert success < 2**30 and h > 70 and max(S, h + 2) < 2**30
    assert S > 30 and T < 2**26 and log_index < 2 * S
    print("log2(A)", log_index)
    print("Omitted-height bounds, failure at ceil(A/d), success at floor(A/d)", failure, success)


def convergents(terms):
    """Return the Taylor coefficients through z^terms from successive continuants."""
    ctx.cap = terms + 1
    z = fmpq_poly([0, 1])
    previous_num, num = fmpq_poly([0]), z
    previous_den, den = fmpq_poly([1]), fmpq_poly([3])
    for r in range(1, terms + 1):
        assert den.degree() == r // 2
        yield r, fmpq_series(num.coeffs()) / fmpq_series(den.coeffs())
        previous_num, num = num, (2 * r + 3) * num - z * previous_num
        previous_den, den = den, (2 * r + 3) * den - z * previous_den


def check_paths(r, coefficients, terms):
    """Independently sum positive path weights, disallowing height r."""
    paths = [fmpq(1)] + [fmpq(0)] * (r - 1)
    for m in range(1, terms + 1):
        assert paths[0] == 3 * coefficients[m]
        for _ in range(2):
            following = [fmpq(0)] * r
            for height, value in enumerate(paths):
                if height:
                    following[height - 1] += value
                if height + 1 < r:
                    following[height + 1] += value / ((2 * height + 3) * (2 * height + 5))
            paths = following


def bernoulli_estimate(coefficients, n):
    sign = (-1) ** (n // 2 + 1)
    return fmpq(sign * factorial(n), 1 << n) * coefficients[n // 2]


def bounds(n, r):
    """One omitted path and a reflection bound for the number of omitted paths."""
    if r >= n // 2:
        return fmpq(0), fmpq(0)
    q = n // 2 - 1 - r
    odd_product = prod(range(1, 2 * r + 2, 2))
    denominator = (1 << n) * 15**q * odd_product**2 * (2 * r + 3)
    lower = fmpq(factorial(n), denominator)
    return lower, comb(n - 2, q) * lower


def controls():
    s, t = 5, 2
    n = 3**t << s
    scale = 1 << (s - 2)
    modulus = 3**t
    hits = [j for j in range(t + 1) if fmpz(1 + (3**j << s)).is_prime()]
    assert hits == [1]
    high, low = fmpq.bernoulli(n), fmpq.bernoulli(n // 2)
    delta = low - high
    z, y = nearest(delta / scale), nearest(n * delta)
    assert z % modulus == y % modulus == 3
    assert first_from_rounded(z, t) == min(hits)
    eta, nu = z - delta / scale, y - n * delta
    assert eta == fmpq(12, 97) and nu == fmpq(3, 97)

    counts = Counter()
    for r, coefficients in convergents(n // 2):
        if r <= 16:
            check_paths(r, coefficients, 32)
            counts["path coefficients"] += 32
        high_r = bernoulli_estimate(coefficients, n)
        low_r = bernoulli_estimate(coefficients, n // 2)
        for degree, error in ((n, high_r - high), (n // 2, low_r - low)):
            lower, upper = bounds(degree, r)
            assert lower <= error <= upper
        if r < n // 4:
            extension = fmpq(factorial(n), factorial(n // 2) * 60 ** (n // 4))
            assert high_r - high >= extension * (low_r - low)

        delta_r = low_r - high_r
        loss = delta - delta_r
        assert loss >= (high_r - high) / 2
        z_r, y_r = nearest(delta_r / scale), nearest(n * delta_r)
        # For a positive loss, rounding downward relative to an integer uses ceil(x-1/2).
        for difference, gap in ((z - z_r, eta + loss / scale), (y - y_r, nu + n * loss)):
            assert difference - fmpq(1, 2) < gap <= difference + fmpq(1, 2)
        assert (z_r == z) == (r >= 121)
        assert (y_r == y) == (r >= 122)
        counts["exact Z"] += int(z_r == z)
        counts["Z residue"] += int(z_r % modulus == z % modulus)
        counts["first position"] += int(first_from_rounded(z_r, t) == min(hits))
        counts["exact Y"] += int(y_r == y)
        counts["Y residue"] += int(y_r % modulus == y % modulus)
        if r in (3, 4, 120, 121, 122):
            print(
                "Depth, Z mod 9, Y mod 9, exact Z, exact Y",
                r,
                z_r % modulus,
                y_r % modulus,
                z_r == z,
                y_r == y,
            )
    assert counts == {
        "path coefficients": 512,
        "exact Z": 24,
        "Z residue": 39,
        "first position": 51,
        "exact Y": 23,
        "Y residue": 35,
    }
    print("Checked counts", dict(counts))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    ctx.prec = 100
    ctx.threads = 1
    start = process_time()
    target_bounds()
    controls()
    print("CPU seconds", process_time() - start)
