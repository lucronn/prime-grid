"""Extract the first nonzero Gaussian coefficient difference using ordinary binomials."""

from fractions import Fraction
from math import comb, gcd, isqrt, prod
from time import process_time

from flint import arb, ctx, fmpz

BITS = 332_192_870


def coefficients(n, values):
    """Recover the first three elementary symmetric functions of n/i modulo n^3."""
    plus, minus, twice = values
    modulus = n**3
    half = pow(2, -1, modulus)
    odd = (minus - plus) * half % modulus
    even = ((minus + plus) * half - 1) % modulus
    cubic = (1 - 2 * odd + 4 * even - twice) * pow(6, -1, modulus) % modulus
    return (odd - cubic) % modulus, even, cubic


def moments(n, values):
    plus = values[0]
    first = (1 - plus) % n
    if len(values) == 1:
        return [first]
    second = (1 - plus * values[1]) % (n * n)
    if len(values) == 2:
        return [first, second]
    a, b, c = coefficients(n, values)
    assert a % n == first and (a * a - 2 * b) % (n * n) == second
    third = (a**3 - 3 * a * b + 3 * c) % (n**3)
    return [first, second, third]


def log_polynomial(degree):
    """Chebyshev projection of log(x) for 1 <= x <= 2, in ascending powers."""
    r = 3 - 2 * arb(2).sqrt()
    result = [-(4 * r).log()] + [arb(0) for _ in range(degree)]
    for j, poly in enumerate(((-3, 2), (17, -24, 8), (-99, 210, -144, 32)), 1):
        if j > degree:
            break
        scale = 2 * (-1)**(j + 1) * r**j / j
        for i, value in enumerate(poly):
            result[i] += value * scale
    return result


def count(n, k, sums):
    """Round the real approximation to the exact residue class of the count."""
    product = n // gcd(sums[0], n)
    if len(sums) == 1:
        modulus = 2
        residue = sums[0] % 2
    else:
        modulus = 24**2
        inv = pow(product, -2, modulus)
        residue = (1 + sums[1] - inv) * pow(1 + inv * (n * n - 1), -1, modulus) % modulus
    poly = log_polynomial(len(sums))
    value = arb(product).log()
    ratio = arb(k) / n
    for j, moment in enumerate(sums, 1):
        value += poly[j] * (ratio**j * moment)
    estimate = value / (arb(k).log() - poly[0])
    multiple = ((estimate - residue) / modulus + arb("0.5")).floor().unique_fmpz()
    assert multiple is not None
    return residue + modulus * int(multiple), product


def bounds():
    r = 3 - 2 * arb(2).sqrt()
    assert arb(2).log() > arb("0.6931")
    wheel = 8 * 29
    allowed = sum(gcd(x, wheel) == 1 and
                  (1 if x % 8 in (1, 3) else -1) * pow(x, 14, 29) % 29 == 1
                  for x in range(wheel))
    assert allowed == 56
    primes = (3, 5, 7, 11, 13, 17, 19, 23)
    density = prod(Fraction(p - 1, p) for p in primes)
    early = Fraction((1 << 27) * allowed, wheel) * density + allowed * (1 << len(primes))
    assert early < 10_614_000
    assert BITS // 25 < 1 << 25
    for degree, j, cap, error, offset, threshold in (
        (3, 26, 10_614_000, "0.00052302", "1.486", 288),
        (3, 29, BITS // 28, "0.00052302", "1.486", 288),
        (2, 84, BITS // 83, "0.004065", "1.153", 288),
        (1, 4200, BITS // 4199, "0.035534", "0.652", 1),
    ):
        assert 2 * r**(degree + 1) / ((degree + 1) * (1 - r)) < arb(error)
        assert log_polynomial(degree)[0] < -arb(offset)
        gap = cap * Fraction(error) / (Fraction(6931, 10000) * j + Fraction(offset))
        assert gap < threshold
        print("degree, band starts, error bound", degree, j, float(gap))


def cyclic(n, k):
    """Subset coefficients at residues zero and one by literal cyclic multiplication."""
    table = [[0] * n for _ in range(k + 1)]
    table[0][0] = 1
    for shift in range(1, n):
        for size in range(min(k, shift), 0, -1):
            before = table[size - 1]
            row = table[size]
            for a, value in enumerate(before):
                row[(a + shift) % n] += value
    return 1 - (-1)**k * (table[k][0] - table[k][1])


def checks():
    tested = direct = repeated = multiple = 0
    for n in range(5, 8192, 2):
        if n % 3 == 0:
            continue
        factors = [(int(p), e) for p, e in fmpz(n).factor()]
        least = factors[0][0]
        last = 1 << (min(isqrt(n), least) - 1).bit_length()
        for k in (last // 2, last):
            assert 1 <= k < 2 * least
            hits = [p for p, e in factors if p <= k]
            expected = [sum((n // p)**j for p in hits) for j in (1, 2, 3)]
            assert expected[0] < n
            bins = ((-1)**k * comb(n - 1, k), comb(n + k, k), (-1)**k * comb(2 * n - 1, k))
            values = [b % (n**3) for b in bins]
            observed = moments(n, values)
            assert observed == expected
            for degree in (1, 2):
                reduced = [b % (n**degree) for b in bins[:degree]]
                assert moments(n, reduced) == expected[:degree]
            assert count(n, k, observed) == (len(hits), prod(hits))
            if n <= 127:
                assert cyclic(n, k) == len(hits)
                direct += 1
            repeated += any(e > 1 and p <= k for p, e in factors)
            multiple += len(hits) > 1
            tested += 1
    print("ordinary, cyclic, repeated, multiple", tested, direct, repeated, multiple)


def rounding_checks():
    """Exercise the decoder beyond one residue period using known prime lists."""
    low = 1 << 25
    primes = []
    for a in range(low + 1, low + 100_000, 2):
        if fmpz(a).is_prime() and pow(-58, (a - 1) // 2, a) == 1:
            primes.append(a)
        if len(primes) == 1153:
            break
    assert len(primes) == 1153
    for size in (576, 1153):
        group = primes[:size]
        product = prod(group)
        n = product * group[0]**2
        powers = [fmpz(n) // p for p in group]
        values = [int(sum(a**j for a in powers)) for j in (1, 2, 3)]
        assert count(n, 2 * low, values) == (size, product)
    for degree, j in ((2, 89), (1, 4423)):
        p = (1 << j) - 1
        n = p**2
        assert count(n, 1 << j, [p**i for i in range(1, degree + 1)]) == (1, p)
    print("decoder controls", 576, 1153, "other degrees", 2, 1)


def skipped_band():
    """A Proth semiprime passing a check made only at the square-root endpoint."""
    s = 3073 + 6 * 13_086
    n = 1 + 58 * (s << 21)**2
    assert 29 * s**2 < 1 << 43
    p, q = 79, 21_494_331_401_145_893_197_487
    assert n == p * q and fmpz(p).is_prime() and fmpz(q).is_prime()
    k = 1 << 41
    assert (k // 2)**2 < n < k**2 and k < q
    assert (1 - comb(n - 1, 128)) % n == q
    # Modulo q all factors are one; use Lucas' theorem modulo p.
    a, b = n - 1, k
    result = 1
    while b:
        result = result * comb(a % p, b % p) % p
        a //= p
        b //= p
    assert result == 1
    print("skipped band", n, p, q, k)


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 160
    start = process_time()
    bounds()
    checks()
    rounding_checks()
    skipped_band()
    print("CPU", process_time() - start)
