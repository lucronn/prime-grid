"""Exact checks for the 85,000-site interpolation obstruction at prefix 44."""

from fractions import Fraction
from math import comb, factorial, gcd, lcm, prod
from random import Random


def power_bounds(base, exponent):
    """Enclose base**exponent in [lo, hi] times 2**shift, rounding outwards."""
    lo = hi = 1
    shift = 0
    for bit in bin(exponent)[2:]:
        factor = base if bit == "1" else 1
        lo = lo * lo * factor
        hi = hi * hi * factor
        drop = max(0, hi.bit_length() - 192)
        lo >>= drop
        hi = -((-hi) >> drop)
        shift = 2 * shift + drop
    return lo, hi, shift


def target_bounds():
    # The certified leading interval from prime_thirteen_hulls.md.
    head = 19557905294721607714413136220326050730373608868847064
    lo, hi, shift = power_bounds(10, 100_000_000 - 70)
    lo *= head
    hi *= head + 1
    H = 332_192_750
    assert lo.bit_length() + shift == hi.bit_length() + shift == H + 1
    drop = H + 1 - 44 - shift
    prefix = lo >> drop
    assert prefix == hi >> drop == 13_915_735_428_593
    lo, hi, shift = power_bounds(3, prefix)
    bits = lo.bit_length() + shift
    assert bits == hi.bit_length() + shift == 22_055_918_824_277
    d = 66_394
    assert d * (H + 1) < bits - 1 and bits < (d + 1) * H

    population = 5_000_000
    start = 10**17 + 14_933_623
    assert start % 6 == 5 and 2**56 < start < start + 6 * (population - 1) < 2**57
    h = 8192
    m = d + h
    k = m + 1
    n = 85_000
    L = 2_600_000
    assert n < 2**18 and m == 74_586
    # Bound e by summing through 1/5! and bounding the remaining geometric tail.
    e_upper = sum(Fraction(1, factorial(i)) for i in range(6)) + Fraction(7, 6 * factorial(6))
    assert e_upper < Fraction(68, 25)
    assert 68**20 < 2**29 * 25**20 and 68 * population < 25 * m * 2**8
    assert 5 * e_upper < 16
    margin = (n - m) * L - 18 * m - Fraction(189, 20) * comb(m, 2)
    assert margin > 0

    height = L + 18 + 57 * n
    assert height + 2 < H and 64 + 2 < H
    assert 2 * (H + 60) + 1 + h * (H + 1) < bits - 4
    lower = bits - 1 + (h + n - k) * H - 3 - n * (H + 58)
    upper = bits + (h + n - k) * (H + 1) + 34 + height + 1 - n * (H + 56)
    error = 18 + L + 57 * d + 302_000_000 - (H + 56)
    denominator = 57 * n + population
    assert error < lower - 1 and upper + 1 < -denominator
    print("Prefix, bits, radix degree", prefix, bits, d)
    print("Pigeonhole log margin, coefficient bits", margin, height)
    print("Main log bounds, error, denominator bits", lower, upper, error, denominator)
    print("Large errors at least", population - n + 1)


def evaluate(coefficients, x):
    result = 0
    for c in reversed(coefficients):
        result = result * x + c
    return result


def controls():
    random = Random(127390)
    tests = vanishing = 0
    for n in range(5, 13):
        for k in range(3, n):
            for a in range(n - k + 1):
                for repeat in range(8):
                    f = (7, 20, 95, 1701)[repeat % 4]
                    population = n + 13
                    sites = [11 + 6*j for j in random.sample(range(population), n)]
                    # Prescribe R=t**a B and scale until all alpha are integral.
                    b = [random.choice([1, 3, -1])]
                    b += [random.randrange(-9, 10) for _ in range(n - k - a)]
                    diffs = [prod(u - v for v in sites if v != u) for u in sites]
                    pairs = list(zip(sites, diffs, strict=True))
                    scale = lcm(*(delta // gcd(delta, evaluate(b, u) * u**a)
                                  for u, delta in pairs))
                    b = [v * scale for v in b]
                    weights = [Fraction(evaluate(b, u), delta) for u, delta in pairs]
                    terms = list(zip(sites, weights, strict=True))
                    alpha = [w * u**a for u, w in terms]
                    assert any(alpha) and all(v.denominator == 1 for v in alpha)
                    assert all(sum(v * u**q for u, v in zip(sites, alpha, strict=True)) == 0
                               for q in range(k - 1))
                    common = lcm(*(w.denominator for w in weights))
                    assert common < prod(sites) * 2**population

                    h = random.randrange(k - 1)
                    d = k - h - 1
                    s = random.randrange(min(h, d) + 1)
                    numerator = [random.randrange(-10, 11) for _ in range(h + 1)]
                    multiplier = [0] * s + [random.choice([-3, 1])]
                    multiplier += [random.randrange(-9, 10) for _ in range(h - s)]
                    x = random.randrange(10, 100_000)
                    z = Fraction(-1, f)
                    main = ((-f)**(h + s + n - k) * evaluate(b, z)
                            * (x * evaluate(multiplier, z) - evaluate(numerator, z))
                            / prod(1 + f*u for u in sites))
                    grouped = correction = Fraction(0)
                    for u, w in terms:
                        modulus = 1 + f * u
                        target = x * evaluate(multiplier, u) - evaluate(numerator, u)
                        q, r = divmod(target + modulus // 2, modulus)
                        grouped += w * u**(d - s) * q
                        correction += w * u**(d - s) * Fraction(r - modulus // 2, modulus)
                    assert grouped == main - correction
                    assert common % grouped.denominator == 0
                    tests += 1
                    vanishing += a > 0
    print("Exact controls, positive vanishing order", tests, vanishing)


if __name__ == "__main__":
    target_bounds()
    controls()
