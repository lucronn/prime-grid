"""Check the constants and reduced examples of the global norm obstruction."""

from fractions import Fraction
from math import cos, isqrt, pi
from time import process_time

from flint import arb, ctx, fmpz_poly

LEVEL = 110730871
BINS = 1 << 48


def constants():
    log2 = arb(2).log()
    assert (2 * BINS).bit_length() < 8500000
    assert 16 > arb.pi() ** 2
    assert 4 * arb.pi() * (1 - (arb(2) / 48) ** 2).sqrt() > 10
    assert Fraction(32, 5 * 48) < Fraction(1, 6)
    assert 64 + 64 * arb.pi() / (5 * 48) < 65
    assert arb(45).log() > 3
    assert 1 / arb(6) + 390 * LEVEL * log2 / BINS < arb(1) / 4
    assert 8 * LEVEL < 1 << 40 and LEVEL - 3 > 40
    assert Fraction(9, 4 * 48 ** 2) < Fraction(1, 2)
    assert 4 * arb.pi() / (48 * (1 - (arb(2) / 48) ** 2) ** 1.5) < 1
    assert arb.pi() / 176 > arb(1) / 100
    assert 2 * LEVEL - 3 * 73820576 >= 0
    assert 1 << (2 * LEVEL - 3 * 73820576) > 20 ** 3
    print("Verified the exp(-2^73820576) threshold")


def reduced_norms():
    """Check that every odd prime divisor at a small level splits completely."""
    x = fmpz_poly([0, 1])
    traces = [fmpz_poly([2]), x]
    while len(traces) <= 32:
        traces.append(x * traces[-1] - traces[-2])
    primes = [q for q in range(3, 2048, 2) if all(q % k for k in range(2, isqrt(q) + 1))]
    tested = 0
    for m in range(4, 7):
        order = 1 << m
        for c in (48, 176):
            for j in range(2, order // 4):
                norm = int(traces[order // 4].resultant(1 + x + c * traces[j]))
                assert norm % 2 == 1
                for q in primes:
                    if norm % q == 0:
                        assert q % order in (1, order - 1)
                        tested += 1
    print("Reduced split prime divisor incidences", tested)
    assert tested > 0


def orbit_check():
    """Reduced numerical control on a nonresonant orbit."""
    order = 1 << 18
    bins = 128
    j = 509
    for k in range(1, bins):
        assert min(k * j % (order // 2), -k * j % (order // 2)) >= bins
    points = [(a / order, (a * j % order) / order) for a in range(1, order, 2)]
    counts = [0] * (bins * bins)
    for x, y in points:
        counts[int(x * bins) * bins + int(y * bins)] += 1
    assert max(counts) * bins ** 2 <= 16 * len(points)
    for c in (48, 176):
        values = [abs(1 + 2 * cos(2 * pi * x) + 2 * c * cos(2 * pi * y))
                  for x, y in points]
        print("Coefficient, points, peak bin count, minimum absolute value",
              c, len(points), max(counts), min(values))
        assert sum(v >= 45 for v in values) * 3 >= len(points)
        assert sum(v < order ** -6 for v in values) <= 5 * order ** (1/3)
        for t in (1, 0.25, 0.0625):
            assert sum(v < t for v in values) <= len(points) * (t/6 + 65/bins)


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 160
    start = process_time()
    constants()
    reduced_norms()
    orbit_check()
    print("CPU seconds", process_time() - start)
