"""Independent Jacobi expansions, positive counts, band enumeration and bounds."""

from collections import Counter
from itertools import combinations
from math import isqrt
from random import Random
from time import process_time

import gmpy2 as gp
import numpy as np
from flint import arb, ctx, fmpz

from grid_sphere_fourread import coordinates
from grid_sphere_jacobi import (
    FIELD,
    HIGH,
    L_BITS,
    LOW,
    WIDTH,
    S,
    coefficient,
    decode,
    label,
    panel,
)
from grid_sphere_jacobiband import DEPTH, floors, scan
from proth_diffusion_pascalwheel import certificate


def product(width, z):
    """Expand the three Jacobi factors in descending degree up to the cutoff."""
    bound = (3 * width // 2) ** 2
    series = [FIELD.zero() for _ in range(bound + 1)]
    series[1] = z ** (width // 2 + 1)
    for r in range(1, (bound + 15) // 18 + 1):
        for shift, factor in ((18 * r, 1), (18 * r - 3, z), (18 * r - 15, z**-1)):
            for j in range(bound, shift, -1):
                if series[j - shift] != 0:
                    series[j] = series[j] + factor * series[j - shift]
    return series


def representations(n):
    for y in range(4, isqrt(n) + 1, 4):
        x = isqrt(n - y * y)
        if x * x + y * y == n:
            yield (x if x % 4 == 1 else -x), y


def reduced():
    length = 4
    widths = (2, 4, 6, 8, 12, 16)
    s = 7
    limit = panel(1 << s, length, 3, 3, max(widths))[0]
    theta = coordinates(limit)
    counts = Counter()
    positions = primes = composites = proposals = confirmed = 0
    for n in widths:
        plain = product(n, FIELD.one())
        weighted = product(n, FIELD.gen())
        table = [
            (i, a + b)
            for i, (a, b) in enumerate(zip(plain, weighted, strict=True))
            if a != b
        ]
        assert len(table) == n
        for u in range(length):
            for v in range(length):
                top, step = panel(1 << s, length, u, v, n)
                value = FIELD.zero()
                for r, weight in table:
                    if theta[top - step * r]:
                        value += weight
                hits = []
                for i in range(n):
                    number = label(top, step, n, i)
                    parity = len(list(representations(number))) % 2
                    assert parity == theta[number]
                    prime = bool(fmpz(number).is_prime())
                    if number < 1 << (3 * s - 1):
                        assert certificate(number, s) == prime
                    assert parity or not prime
                    primes += prime
                    positions += 1
                    composites += parity and not prime
                    if parity:
                        hits.append(i)
                counts[len(hits)] += 1
                assert value == coefficient(hits)
                result = decode(value, n)
                if len(hits) <= 2:
                    assert result == tuple(hits)
                if result:
                    proposals += 1
                    confirmed += bool(fmpz(label(top, step, n, result[0])).is_prime())
    print("Whole grids by number of marks", sorted(counts.items()))
    print(
        "Addresses, primes, composite marks, proposed, confirmed",
        positions,
        primes,
        composites,
        proposals,
        confirmed,
    )
    assert sum(counts.values()) == 96 and positions == 768


def small_bands():
    total = nonempty = points = 0
    for s in (7, 8, 9, 10):
        for n in (2, 4, 6, 8, 12, 16):
            for u in range(4):
                for v in range(4):
                    top, step = panel(1 << s, 4, u, v, n)
                    g = ((25 * top).bit_length() + 5) // 4
                    if g >= s:
                        continue
                    expected = []
                    for i in range(n):
                        for x, y in representations(label(top, step, n, i)):
                            if (4 * x + 3 * y) % (1 << g) == 0:
                                expected.append((i, x, y))
                    assert sorted(expected) == scan(top, step, n, g)
                    total += 1
                    nonempty += bool(expected)
                    points += len(expected)
    print("Bands, nonempty, points", total, nonempty, points)
    assert nonempty > 0


def boundary_checks():
    rng = Random(721409)
    count = ambiguous = 0
    for bits in (19, 79, 80, 81, 143, 900):
        q = 1 << bits
        squares = np.array(
            [0, 1, (3 * WIDTH // 2 - 1) ** 2, (1 << 47) - 1]
            + [rng.randrange(1 << 47) for _ in range(48)],
            dtype=np.int64,
        )
        for a, c in [(q - 1, q - 1), (q - 1, 0), (q - 1, 1), (0, 0)] + [
            (rng.randrange(q), rng.randrange(q)) for _ in range(18)
        ]:
            low, high = floors(gp.mpz(a), gp.mpz(c), bits, squares)
            truth = np.array([(a + c * int(t)) // q for t in squares], dtype=np.int64)
            assert np.all((low <= truth) & (truth <= high) & (high <= low + 1))
            count += len(low)
            ambiguous += int((high > low).sum())
    print("Quotient brackets and ambiguous cases", count, ambiguous)
    assert ambiguous > 0
    seen = set()
    for size in range(3):
        for subset in combinations(range(32), size):
            value = coefficient(subset)
            assert value not in seen and decode(value, 32) == subset
            seen.add(value)
    print("Distinct codes up to two marks", len(seen))


def coverage():
    ctx.prec = 150
    two = arb(2)
    rho = arb.pi() * 31 / 8
    slack = 6_962_400
    min_radius = LOW // 2
    boundary = (HIGH + 1) // 2 + S - 3 + 48_402_920 + slack - 332_192_816
    assert boundary == -84 and 256 * 32 * two**boundary / arb.pi() < two**-72
    assert rho * (1 + two**-72) < 13
    assert 52 * WIDTH * two**-DEPTH < two**-83_048_190
    assert S + L_BITS + 48_402_917 == 332_192_816
    for cost, probes in [(110_730_902, 0), (75, 83_048_120)]:
        upper = (
            52
            * WIDTH
            * (
                9 * two ** ((3 * cost - 2 * min_radius) / arb(4))
                + two ** (cost + 1 - S)
            )
        )
        print(
            "Work bits, probe bits, coverage ceiling", cost, probes, upper * two**probes
        )
        assert upper * two**probes < arb("0.41")


if __name__ == "__main__":
    start = process_time()
    reduced()
    small_bands()
    boundary_checks()
    coverage()
    print("CPU", process_time() - start)
