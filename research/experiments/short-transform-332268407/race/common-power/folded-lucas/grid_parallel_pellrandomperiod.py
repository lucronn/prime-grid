"""Bound missed primes and test a weighted convolution over random periods."""

from fractions import Fraction
from math import gcd
from time import process_time

from flint import arb, ctx, fmpz

from grid_parallel_pellnormread import WIDTH, M, positions

BITS = M + 28
TOLERANCE = Fraction(1, 16)
THRESHOLD = 1 - TOLERANCE
ACCEPT = 1 - 2 * TOLERANCE


def progression(last, first):
    """Count and sum squares in first, first+3, ..., up to last."""
    count = (last - first) // 3 + 1
    squares = count * first**2 + 3 * first * count * (count - 1)
    squares += 9 * count * (count - 1) * (2 * count - 1) // 6
    return count, squares


def target_weight():
    """Upper bound on the total squared size relative to X=Q*WIDTH."""
    rows = ((3 * WIDTH // 4, 2), (3 * WIDTH // 4, 3), ((WIDTH - 1) // 3, 3), ((WIDTH - 1) // 3, 1))
    totals = [progression(last, first) for last, first in rows]
    count, squares = (sum(column) for column in zip(*totals, strict=True))
    assert count == 193_870_051 and squares == 1_972_588_862_597_132_390_616_970
    assert BITS == 332_192_835 and WIDTH == 1 << 28
    assert Fraction(squares, WIDTH**2) + Fraction(3 * count, 2**100) < 27_375_170
    return 27_375_170


def missed_bound(extra, fewer, weight):
    """Exact rational bound using log(2)<.694 and pi^2/3<3.29."""
    total = BITS + extra
    random_bits = (total + 1) // 2 - fewer
    assert 14 <= extra <= 48 and 0 <= fewer <= 70 and 100 < random_bits < M - 2
    harmonic = Fraction(329, 100) * (1 + (Fraction(694, 1000) * total + 2) / 4)
    bound = weight * (harmonic + 1 + 12 * 2**fewer) / (ACCEPT * (2**extra - 1) ** 2)
    return random_bits, bound


def production():
    family = target_weight()
    single = Fraction(750_001, 1_000_000) ** 2
    assert arb.pi() ** 2 / 3 < arb("3.29")
    assert arb(2).log() < arb("0.694")
    for extra, fewer in ((14, 0), (16, 0), (27, 0), (29, 0), (30, 0), (48, 0), (48, 27)):
        bits, all_loss = missed_bound(extra, fewer, family)
        _, one_loss = missed_bound(extra, fewer, single)
        print(
            "R, B, one-prime bound and family bound",
            extra,
            bits,
            float(one_loss),
            float(min(1, all_loss)),
        )
    assert missed_bound(14, 0, single)[1] < Fraction(455, 1000)
    assert missed_bound(30, 0, family)[1] < Fraction(52, 10000)
    assert missed_bound(48, 0, family)[1] < Fraction(75, 10**15)
    assert missed_bound(48, 27, family)[1] < Fraction(1, 10**12)


def kernel(period):
    """Two entries per opposite pair, excluding the two unit representatives of 1."""
    g = [arb(0)] * period
    inverse = []
    step = (arb.pi() / period) ** 2
    for x in range(3, period // 2, 2):
        if gcd(x, period) == 1:
            g[x] = g[period - x] = step / (arb(x) / period).sin_pi() ** 2
            inverse.append((x, pow(x, -1, period)))
    return g, inverse


def check_truncated(period, n, score):
    """Directly sum pairs of signed integers, with a rigorous discarded-tail bound."""
    prefix = Fraction(0)
    # Each representative a has the two signed lifts a and a-F of absolute value < F.
    for a in range(2, period - 1):
        if gcd(a, period) != 1:
            continue
        b = n * pow(a, -1, period) % period
        if b in (1, period - 1):
            continue
        for x in (a, a - period):
            for y in (b, b - period):
                assert (x * y - n) % period == 0
                prefix += Fraction(n * n, 2 * x * x * y * y)
    low = arb(prefix.numerator) / prefix.denominator
    assert low < score < low + 6 * (arb(n) / period) ** 2


def reduced(m, bits, extra):
    """Exhaust every random draw on a small signed grid."""
    q = 1 << m
    size = 16
    labels = [abs(1 + r * q) for r in positions(size)]
    prime = {n: bool(fmpz(n).is_prime()) for n in labels}
    draws = 1 << bits
    shift = m + 4 + extra - bits
    assert 2 * draws - 1 < min(labels) and max(labels) < draws << shift
    cutoff = arb(ACCEPT.numerator) / ACCEPT.denominator
    nonunits = rejected = bad_draws = 0
    for u in range(draws, 2 * draws):
        period = u << shift
        g, inverse = kernel(period)
        failed = False
        for n in labels:
            if gcd(n, period) != 1:
                nonunits += 1
                assert not prime[n]
                continue
            # Pair x and -x to cancel the factor of two.
            score = n * n * sum(g[x] * g[n * y % period] for x, y in inverse)
            if m == 5 and extra == 0 and u == draws:
                check_truncated(period, n, score)
            assert score.rad() < arb(2) ** -70
            if prime[n]:
                # Use the conservative condition ensuring every allowed rounded score passes.
                assert score < cutoff or score > cutoff
                if score > cutoff:
                    rejected += 1
                    failed = True
            else:
                assert score > 1
        bad_draws += failed
    primes = draws * sum(prime.values())
    print(
        "m, B, R, draws, primes, outside margin, bad draws, nonunits",
        m,
        bits,
        extra,
        draws,
        primes,
        rejected,
        bad_draws,
        nonunits,
    )
    return draws * len(labels), primes, rejected, bad_draws, nonunits


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.prec = 128
    ctx.threads = 1
    production()
    start = process_time()
    runs = [reduced(m, bits, extra) for m, bits in ((5, 3), (7, 4)) for extra in range(4)]
    totals = tuple(sum(col) for col in zip(*runs, strict=True))
    assert totals == (1056, 608, 74, 34, 88)
    print("Totals and CPU seconds", totals, process_time() - start)
