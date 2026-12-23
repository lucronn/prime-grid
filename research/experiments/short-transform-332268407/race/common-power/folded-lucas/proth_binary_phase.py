"""Scaled checks for a common binary digit filter and its prize-size bounds."""
from fractions import Fraction
from math import gcd, isqrt, lcm

from flint import fmpz


# A fixed replay draw. The bound is for a fresh random draw.
Q = 12_595_762_810_509_136_963
T = 4_272_285_900_443_374_790
RADIX = 1 << 32


def check_family(pairs, m, x, sieve=1):
    """Build one common exponent and check every label against FLINT."""
    unit = 1 << (m - 1)
    w = 1 + (x << (m - 2))
    r = lcm(*(u for u, _ in pairs))
    common = r * r * x * w
    exponent = common << (m - 2)
    small_power = pow(2, exponent, Q) + 1
    assert x % 2 and small_power % Q
    hits = rejects = extras = 0
    seen = set()
    for u, s in pairs:
        assert u % 2 and s % 2 and gcd(u, s) == 1
        denominator = u * u + 4 * s * s
        assert w % (denominator * sieve) == 0
        assert gcd(denominator, 2 * u * u * x) == 1
        assert denominator + (u * x)**2 < unit
        quotient = w // denominator
        h = u * u * x * quotient
        n = 1 + (h << m)
        assert n not in seen
        seen.add(n)
        assert common % h == 0 and (common // h) % 2
        a = 2 * u * u * quotient - 1
        b = u * s * quotient
        assert a * a + 16 * b * b == n and b % 2
        prime = bool(fmpz(n).is_prime())
        if prime:
            assert pow(2, (n - 1) // 4, n) == n - 1
        if n % Q == 0:
            assert not prime
            rejects += 1
            continue
        residue = pow(2, exponent, Q * n)
        assert gcd(residue + 1, n) == (n if prime else 1)
        exact = ((T * residue) % (Q * n)) * RADIX // (Q * n)
        predicted = (T * small_power * pow(n, -1, Q) % Q) * RADIX // Q
        if prime:
            assert exact == predicted
            hits += 1
        else:
            rejects += exact != predicted
            extras += exact == predicted
    return hits, rejects, extras


def first_odd_x(m, modulus, start):
    x = start + (-pow(2, 2 - m, modulus) - start) % modulus
    if x % 2 == 0:
        x += modulus
    return x


def scaled_checks():
    # Direct analogue of the squared-lcm construction with D=5, N=25.
    sieve = lcm(*range(1, 26, 2))
    modulus = 5 * sieve**2
    x = first_odd_x(160, modulus, 1 << 70)
    assert x < 1 << 71
    pairs = [(1, 1), (7, 3), (9, 1), (11, 1)]
    print("Squared-lcm control (prime hits, rejects, false matches):",
          check_family(pairs, 160, x, sieve))

    # A wider sample using exactly the divisibility needed for these slopes.
    pairs = [(u, s) for u in range(1, 12, 2) for s in range(1, 12, 2)
             if gcd(u, s) == 1]
    modulus = lcm(*(u * u + 4 * s * s for u, s in pairs))
    m = 2 * modulus.bit_length() + 35
    x = first_odd_x(m, modulus, 0)
    runs = [check_family(pairs, m, x + 2 * j * modulus) for j in range(64)]
    totals = tuple(map(sum, zip(*runs)))
    print("Wider controls (m, labels per run, runs, totals):", m, len(pairs),
          len(runs), totals)
    assert totals == (19, 1837, 0)


def size_and_error():
    m, k = 125_000_000, 41_096_440
    divisor, limit = 32_045, 10_000_000
    bound = divisor * limit
    assert 1 + divisor.bit_length() + 4 * limit < k
    assert bound.bit_length() + 2 * (k + 1) + 1 < m - 1
    lower = 2 * (m + k) - 2 - bound.bit_length()
    upper = 2 * (m + k + 1)
    assert lower * 30102999566 > 100_000_000 * 10**11
    print("Maximum u, lower and upper binary exponents:", isqrt(bound), lower, upper)
    depth = RADIX // 2 - 1
    loss = Fraction(22, 7)**2 / 4
    divisors = (upper + 65) // 63
    error = 6_000_000 * loss * (Fraction(1, depth) + loss * divisors / (15 * 10**16))
    error *= Fraction(1 << 63, (1 << 63) - 1)
    print("Expected false matches bounded by", float(error))
    assert error < Fraction(8186, 1_000_000)


if __name__ == "__main__":
    assert fmpz(Q).is_prime() and 0 < T < Q
    size_and_error()
    scaled_checks()
