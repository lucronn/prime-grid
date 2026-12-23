"""Exact checks of truncated reciprocal words and the adjacent-cutoff bound."""
from fractions import Fraction
from math import ceil, floor, log2


RADIX = 1 << 32
Q = 12_595_762_810_509_136_963
T_DRAW = 4_272_285_900_443_374_790


def full_bounds():
    m = 166_216_052
    # Baker–Wüstholz constant for three logs in degree two, using ln(12)<3.
    assert 18 * 24 * 3**4 * 64**5 * 3 < 2**47
    assert 2 * m - 3 + 2 * (1 << 22) < 341_000_000
    assert 2 * m + 183 < 3 * (m - 22)
    loss = Fraction(22, 7)**2 / 4
    divisors = (4 * m + 125) // 63
    probability = loss * (Fraction(1, 1 << 31) + loss * divisors / (15 * 10**16))
    probability *= Fraction(1 << 63, (1 << 63) - 1)
    print("Full-scale word match bound:", float(probability))
    assert probability < Fraction(16, 10**10)


def word_matches(draws, exponent, n, numerator, denominator):
    matches = 0
    for q, t in draws:
        scaled = (RADIX * t) << exponent
        correct = scaled // (q * n) % RADIX
        truncated = (scaled * numerator) // (q * denominator) % RADIX
        matches += correct == truncated
    return matches


def replay(u, s):
    # r=3, W=65, lcm(1,3)=3. Both slopes share E.
    m, exponent = 8, 37_440
    a = u * u + 4 * s * s
    unit = u << (m - 1)
    n = 1 + (u * u * (65 // a) << m)
    rho = log2(unit) - log2(a) / 2
    d = exponent // (m - 1)
    start = floor((exponent - 2 * m - 66) / rho) - 1
    sufficient = ceil((exponent + 117) / rho)
    small_cutoff = ceil((exponent + 32 + log2(30) + log2(a) / 2) / rho)
    # Certify the floating-point choices by integer comparisons.
    target = 1 << (2 * (exponent - 2 * m - 66))
    assert unit**(2 * (start + 1)) <= target * a**(start + 1)
    assert unit**(2 * (start + 2)) > target * a**(start + 2)
    assert unit**(2 * sufficient) >= a**sufficient << (2 * (exponent + 117))
    assert unit**(2 * small_cutoff) > (RADIX * 30)**2 * a**(small_cutoff + 1) << (2 * exponent)

    small_draws = [(q, t) for q in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31)
                   for t in range(1, q)]
    fixed_draws = [(Q, (i * T_DRAW) % Q) for i in range(1, 9)]
    small_tests = {d, d + 64, small_cutoff}
    fixed_tests = {d, d + 64, start, start + 1, sufficient}
    numerator = 0
    current, following = 0, 1
    large_tail = False
    print("u, s, n, naive cutoff:", u, s, n, d)
    for j in range(sufficient + 1):
        if j in small_tests or j in fixed_tests:
            denominator = unit**(j + 1)
            tail = (-1)**j * (unit * following + a * current)
            assert denominator - n * numerator == tail
            if j in (start, start + 1):
                shifted = abs(tail) << exponent
                large_tail |= shifted > (n * denominator << 65)
                assert shifted < n * denominator << (4 * m + 90)
            if j in small_tests:
                hits = word_matches(small_draws, exponent, n, numerator, denominator)
                print("  Small q:", j, hits, "of", len(small_draws))
                assert hits == (len(small_draws) if j == small_cutoff else 0)
            if j in fixed_tests:
                hits = word_matches(fixed_draws, exponent, n, numerator, denominator)
                print("  64-bit q:", j, hits, "of", len(fixed_draws))
                if j == sufficient:
                    assert hits == len(fixed_draws)
        # Independent prefix numerator with the common denominator unit^(j+2).
        numerator = unit * numerator + (-1)**j * a * following
        current, following = following, 2 * u * following - a * current
    assert large_tail


if __name__ == "__main__":
    full_bounds()
    replay(1, 1)
    replay(3, 1)
