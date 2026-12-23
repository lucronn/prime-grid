"""Independent point enumeration, seed inversion and full-size counting bounds."""

from collections import defaultdict
from math import gcd, isqrt
from time import process_time

import gmpy2 as gp
from flint import arb, ctx

from grid_sphere_aligned import HIGH
from grid_sphere_four import (
    SIZE,
    M,
    S,
    Y,
    Z,
    obstructions,
)
from grid_sphere_fourbalance import BUDGET
from grid_sphere_fourband import DEPTH_BITS, direction, squares
from grid_sphere_window import primes
from proth_eta_strips import simple_root


def square_checks():
    count = 0
    for bits in range(1, 14):
        base = 1 << bits
        explicit = defaultdict(list)
        for i in range(base):
            explicit[i * i % base].append(i)
        for n in range(base):
            classes = squares(gp.mpz(n), bits)
            roots = sorted(i for r, h in classes for i in range(r, base, h))
            assert roots == explicit[n]
            count += 1
    print("Square residues checked", count)


def bands():
    totals = [0, 0, 0]
    for m, g in [(19, 9), (21, 10), (23, 10)]:
        z = 31
        radius = isqrt((z + 1) << m)
        points = defaultdict(list)
        # Enumerate ordinates and solve the linear constraint for the abscissa.
        for y in range(4, radius + 1, 4):
            residue = (-3 * (y // 4)) % (1 << (g - 2))
            if residue % 4 != 1:
                continue
            first = (residue + radius) % (1 << (g - 2)) - radius
            for x in range(first, radius + 1, 1 << (g - 2)):
                i, b = divmod(x * x + y * y, 1 << m)
                if i < z and b % (1 << (g + 1)) == 1:
                    points[b].append((z - i, x, y))
        for b in range(1, 1 << m, 1 << (g + 1)):
            actual = direction(gp.mpz(b), m, z, g, range(1, z + 1))
            assert actual == sorted(points[b])
            totals[0] += 1
            totals[1] += bool(actual)
            totals[2] += len(actual)
    print("Draws, nonempty bands, points", totals)


def seed_checks(k):
    """For every seed in a small box, check uniqueness on its entire phase."""
    u = 1 << k
    h = 1 << (k // 2 - 2)
    good = occupied = collisions = 0
    counts = defaultdict(int)
    for t in range(u):
        z0 = simple_root(2, 1, 2 * t * t, 0, k)
        x = 1 + 4 * z0
        d = -4 * t * pow(x, -1, u) % u
        short = any(
            abs((q * d + u // 2) % u - u // 2) <= 2 * h for q in range(1, h + 1)
        )
        good += not short
        # Work with expansion coefficients, cross-check a second evaluation.
        phase0, rem = divmod(z0 + 2 * z0**2 + 2 * t**2, u)
        assert rem == 0
        seen = set()
        for v in range(h + 1):
            for a in range(-h, h + 1):
                e = (phase0 + x * a + 4 * t * v) % u
                z, j = z0 + u * a, t + u * v
                assert (z + 2 * z**2 + 2 * j**2) % (u * u) == u * e
                if not short:
                    counts[e] += 1
                    assert e not in seen
                seen.add(e)
        if short:
            assert len(seen) < (h + 1) * (2 * h + 1)
            collisions += 1
        occupied += len(seen)
    assert u - good <= sum(4 * h + 4 * gcd(q, u) for q in range(1, h + 1))
    print(
        "Bits, good, colliding, occupied rows, min/max good per phase",
        k,
        good,
        collisions,
        occupied,
        min(counts.values()),
        max(counts.values()),
    )


def constants():
    ctx.prec = 140
    two = arb(2)
    k = S - 3
    radius = (M + Z.bit_length() + 1) // 2
    width = radius - 2 - k
    assert (k, radius, width) == (110_730_978, 166_096_419, 55_365_439)
    length = 218_412_121
    tail = length - k
    assert tail == 107_681_143
    g = DEPTH_BITS
    assert M - 2 * g == 166_096_389 and radius + 4 <= 2 * g - 1
    assert (M - 2 * g + 1) // 2 == 83_048_195
    assert (M + Z.bit_length() + 2) // 3 - g + 2 == 27_682_736
    assert k - g + 2 == 27_682_768
    rho = arb(1)
    for p in list(map(int, primes(Y))) + list(obstructions().values()):
        rho *= 1 - arb(1 if p % 4 == 1 else -1) / p
    mass = arb.pi() * rho / 4
    assert arb("1.00018609449988") < mass < arb("1.00018609449989")
    print("Odd class factor and expected total per address", rho, mass)
    level = 52_290_000
    side = 52_300_000
    assert 256 * (1 + 2 * level * two.log()) ** 8 < two**218
    assert 218 + 2 + level - side < -9700
    upper = (
        4 * arb("24.54078") / (arb.pi() * rho * (level * two.log() - 4)) + two**-9700
    )
    assert upper < arb("6.77e-7")
    assert (1 - upper) ** 1_023_000 > arb("0.5")
    print("Uniform pair prime upper bound", upper)
    assert radius + k + 3_049_709 + 52_300_000 - (M - 3) <= -15_704
    assert BUDGET * SIZE * arb("1.001") * two ** (2 - g) < two**-83_048_185
    bad = two ** (2 + 2 * width - k) + 4 * (1 + arb(width) / 2) * two ** (width - k)
    assert bad < arb("1.001") * two**-98
    assert BUDGET * SIZE * arb("1.001") * bad < arb("0.6") * two**-73
    assert 2 + k * two.log() < two**27
    assert 7 + 3 * 27 + k - 3 * 52_300_000 == -46_168_934
    assert 9**16 > 4**25 and 16 * HIGH < 25 * length
    moment = 18 * (1 + HIGH * two.log()) ** 9 * (1 + arb(81) / Y).exp()
    assert moment < two**256 and tail - 360 == 107_680_783
    n = M - (2 * k + 3)
    probes = 44_500_000
    p = arb(probes) / n
    log_rank = -(probes * p.log() + (n - probes) * (1 - p).log()) / two.log()
    assert n == 110_730_854 and log_rank < tail - 46_651
    print("High bits and log2 rank upper bound for local probes", n, log_rank)


if __name__ == "__main__":
    start = process_time()
    square_checks()
    bands()
    for bits in (6, 8, 10):
        seed_checks(bits)
    constants()
    print("Total CPU", process_time() - start)
