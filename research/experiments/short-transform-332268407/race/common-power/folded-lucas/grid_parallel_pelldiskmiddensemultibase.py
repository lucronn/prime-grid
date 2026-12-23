"""Check the four static templates and variable-gap Proth bounds."""

from fractions import Fraction
from itertools import pairwise, product
from math import gcd, lcm, prod

from flint import ctx, fmpz, fmpz_poly

from grid_parallel_pelldiskmiddensefixedpower import MASS, X
from grid_parallel_pelldiskmiddensejointtest import WRITES, Q
from suffix import schedule

ONE = X - 1
THREE = X**2 + X + 1
FIVE = X**4 + X**3 + X**2 + X + 1
TEMPLATES = (ONE**4, ONE**2 * THREE, THREE**2, FIVE)
BASES = (3, 12, 75)


def block(gaps):
    """Return the coefficient and additive loss in the window inequality."""
    assert sum(gaps) >= 57 and min(gaps) > 0
    coefficient = 5 + 4 * 2 ** max(gaps)
    loss = sum(16 + 20 * (2**g + 1) for g in gaps)
    return coefficient, loss


def best_pack(times, bits):
    """Best disjoint-window bound for a lower estimate of log2 M."""
    best = [Fraction(0)]
    left = 0
    for right, end in enumerate(times):
        best.append(best[-1])
        if end - times[left] < 57:
            continue
        while end - times[left + 1] >= 57:
            left += 1
        gaps = [times[i + 1] - times[i] for i in range(left, right)]
        if max(gaps) > 50:
            continue
        coefficient, loss = block(gaps)
        best[-1] = max(best[-1], best[left] + Fraction(bits - loss, coefficient))
    return best[-1]


def budgets():
    s, _ = schedule(Q, 32)
    length = Q - s - 1
    for stride in (1, 2, 4, 5, 6, 7, 8):
        steps = (57 + stride - 1) // stride
        windows = ((length - 1) // stride + 1) // (steps + 1)
        cost, loss = block([stride] * steps)
        cap = (WRITES // (windows * 5)) * cost + loss
        print(
            "Stride, windows, residual cap, share",
            stride,
            windows,
            cap,
            max(0, float(1 - Fraction(cap, MASS))),
        )
    # Two tight clusters of different spacings, repeated every 2048 steps.
    times = [*range(58), *range(100, 158, 2), 158]
    repeat = length // 2048
    for fraction in (Fraction(1), Fraction(3, 4), Fraction(1, 2)):
        lower = best_pack(times, int(fraction * MASS))
        assert lower == Fraction(int(fraction * MASS) - 57 * 76, 13) + Fraction(
            int(fraction * MASS) - 29 * 116, 21
        )
        print(
            "Mixed residual fraction, years",
            fraction,
            float(5 * lower * repeat / WRITES),
        )


def controls():
    tests = prime_checks = windows = stricter = common = incomplete = 0
    for q in range(24, 161, 4):
        values = []
        for k in range(1, 3000, 30):
            n = 1 + (k << q)
            if all(n % p for p in range(2, 128)):
                values.append(n)
            if len(values) == 16:
                break
        assert len(values) == 16
        modulus = lcm(*values)
        primes = prod(n for n in values if fmpz(n).is_prime())
        s = 1 + (max(values).bit_length() + 1) // 2
        assert (2**s - 1) ** 2 > max(values)
        tables = []
        for base in BASES:
            z = pow(base, 1 << (s - 1), modulus)
            masses = [gcd(modulus, int(poly(z))) for poly in TEMPLATES]
            tables.append(masses)
            union = gcd(modulus, pow(pow(z, 15, modulus) - 1, 4, modulus))
            assert all(union % part == 0 for part in masses)
            stricter += union > max(masses)
            assert gcd(primes, union) == 1
            prime_checks += 1
            for t in (0, 1, s - 2, s - 1, s, q - 5):
                value = pow(base, 1 << t, modulus)
                for poly, part in zip(TEMPLATES, masses):
                    share = gcd(modulus, int(poly(value)))
                    assert part % share == 0
                    if t >= s - 1:
                        assert (
                            share == part
                            and int(poly(value)) * (modulus // part) % modulus == 0
                        )
                    tests += 1
                for order in (1, 2, 3, 4, 5, 6, 8, 10, 12):
                    phi = fmpz_poly.cyclotomic(order)
                    odd = order // (order & -order)
                    reduced = fmpz_poly.cyclotomic(odd)
                    assert (
                        gcd(modulus, int(reduced(z))) % gcd(modulus, int(phi(value)))
                        == 0
                    )
            if q - s - 5 >= 57:
                # First row leaves one slot for X-a. Every later row
                # includes X-1 so a path can enter a cyclotomic factor.
                times = [s - 1 + t for t in (*range(0, 54, 5), 53, 57)]
                gaps = [b - a for a, b in pairwise(times)]
                coef, loss = block(gaps)
                first = ONE**2
                residual = modulus // gcd(modulus, int(first(z)))
                a = z % residual + 2 * residual
                assert int(first(z)) * (z - a) % modulus == 0
                width = max(
                    abs(int(c)).bit_length() for c in (first * (X - a)).coeffs()
                )
                certificate = 1
                upper_bits = 0
                for gap, t in zip(gaps, times[1:]):
                    value = pow(base, 1 << t, modulus)
                    row = ONE * (X - value)
                    width += max(abs(int(c)).bit_length() for c in row.coeffs())
                    for root in (a,) if t == times[1] else (a, 1):
                        power = root ** (1 << gap)
                        for edge in (power - value, power - 1):
                            if edge:
                                upper_bits += abs(edge).bit_length()
                                certificate = certificate * (edge % residual) % residual
                    a = value
                assert certificate % residual == 0
                assert upper_bits <= coef * width + loss
                incomplete += residual < modulus
                windows += 1
        common += max(gcd(*row) for row in product(*tables)) > 1
        for row in product(*tables):
            assert prod(modulus // mass for mass in row) % (modulus // gcd(*row)) == 0
    print(
        "Template checks, prime guards, stricter, common, sparse windows, reduced",
        tests,
        prime_checks,
        stricter,
        common,
        windows,
        incomplete,
    )
    assert stricter and incomplete


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    budgets()
    controls()
