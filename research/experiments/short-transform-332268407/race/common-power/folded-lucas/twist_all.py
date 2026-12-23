"""Exact margins and a small Fourier replay for the smoothed prime twist."""

from cmath import exp, pi
from decimal import Decimal, localcontext
from fractions import Fraction
from functools import cache
from itertools import product
from math import gcd, isqrt, prod


MODULUS_BITS = 332_192_839


def bias_bound(bits, modulus_bits=MODULUS_BITS):
    """GRH bound for ideal or rounded weights on the unit primes."""
    assert 80 <= bits <= 256 and bits % 2 == 0
    x = 1 << bits
    root = 1 << (bits // 2)
    log_x = Fraction(7 * bits, 10)
    log_n = Fraction(7 * modulus_bits, 10)
    zeros = (log_n + 4) / 3
    kernel_error = 8 + (2 + 8 * (zeros + 7)) / (x * root)
    rounding = 3 + log_x
    losses = root * log_x + log_n + rounding
    mass = Fraction(3, 32) * (Fraction(3 * 69, 8 * 100) * x - log_x)
    assert mass - losses >= Fraction(x, 45)
    assert kernel_error + log_n + rounding < root
    bound = 45 * (zeros + log_x + 1) / root
    assert bound < Fraction(1, 1 << (bits // 2 - 32))
    return bound


def twice_atanh(num, den, bits):
    """Lower approximation scaled by X², for 0 <= num/den <= 1/3."""
    term = (num << (2 * bits)) // den
    num_sq = num * num
    den_sq = den * den
    total = 0
    for k in range(bits):
        total += term // (2 * k + 1)
        term = term * num_sq // den_sq
    return 2 * total


@cache
def scaled_log_two(bits):
    return twice_atanh(1, 3, bits)


def twist_weight(p, bits):
    """Integer acceptance weight. The caller checks primality and coprimality."""
    x = 1 << bits
    if bits < 10 or not 2 <= p < x:
        raise ValueError("expected bits >= 10 and 2 <= p < 2^bits")
    exponent = p.bit_length() - 1
    base = 1 << exponent
    log_fixed = exponent * scaled_log_two(bits) + twice_atanh(p - base, p + base, bits)
    log_scaled = log_fixed >> bits
    power_scaled = isqrt(p**3 // x)
    return log_scaled * power_scaled * (x - p) // (x * x)


def check_rounding(p, bits):
    x = 1 << bits
    weight = twist_weight(p, bits)
    assert 0 <= weight <= bits * x // 4
    with localcontext() as ctx:
        ctx.prec = bits + 16
        ratio = Decimal(p) / x
        target = Decimal(p).ln() * ratio * ratio.sqrt() * (x - p)
        assert 0 <= target - weight < 3 + Decimal(7 * bits) / 10
    return weight


def check_characters(weights, components):
    """Check every character on a small product of cyclic groups."""
    n = prod(q for q, _ in components)
    logs = []
    for q, generator in components:
        order = sum(gcd(a, q) == 1 for a in range(q))
        table = {pow(generator, j, q): j for j in range(order)}
        assert len(table) == order
        logs.append(table)
    grouped = [0] * n
    for p, value in weights.items():
        if gcd(p, n) == 1:
            grouped[p % n] += value
    mass = sum(grouped)
    assert mass > 0
    energy = 0
    count = complex_count = 0
    for frequencies in product(*(range(len(table)) for table in logs)):
        def symbol(a):
            phase = sum(f * table[a % q] / len(table)
                        for (q, _), table, f in zip(components, logs, frequencies))
            return exp(2j * pi * phase)

        values = {a: symbol(a) for a in range(n) if gcd(a, n) == 1}
        direct = sum(w * values[p % n] for p, w in weights.items() if p % n in values)
        transformed = sum(grouped[a] * v for a, v in values.items())
        assert abs(direct - transformed) < 1e-11 * mass
        if any(frequencies):
            assert abs(sum(values.values())) < 1e-11
        else:
            assert abs(direct - mass) < 1e-11 * mass
        energy += abs(direct / mass)**2
        count += 1
        complex_count += any(abs(v.imag) > 1e-9 for v in values.values())
    assert abs(energy - count * sum((w / mass)**2 for w in grouped)) < 1e-11
    return count, complex_count


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    first = 2 * (Fraction(1, 3) + Fraction(1, 81))
    tail = 2 * Fraction(1, 5 * 3**5) / (1 - Fraction(1, 9))
    assert Fraction(69, 100) < first < first + tail < Fraction(7, 10)
    for bits in range(80, 257, 2):
        bound = bias_bound(bits)
        if bits in (80, 96, 128, 256):
            print(f"{bits} bits, GRH bound {float(bound):.9g} < 2^-{bits // 2 - 32}")
        x = 1 << bits
        for a in (2, 3, x // 4, x // 2 - 1, x // 2, x * 3 // 5, x - 1):
            check_rounding(a, bits)
    weights = {p: check_rounding(p, 12) for p in range(2, 4096)
               if all(p % d for d in range(2, isqrt(p) + 1))}
    counts = [check_characters(weights, group) for group in (
        [(5, 2)], [(9, 2)], [(3, 2), (5, 2)], [(5, 2), (7, 3)], [(9, 2), (5, 2)]
    )]
    print("toy primes, characters, nonreal characters", len(weights),
          sum(c for c, _ in counts), sum(r for _, r in counts))
