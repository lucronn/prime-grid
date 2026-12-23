"""Finite bounds for rejecting whole slope classes in the ordinary prime search."""

from fractions import Fraction
from itertools import pairwise
from math import gcd, isqrt
from time import process_time

import gmpy2 as gp

from grid_sphere_plain import R, S, Y, parameters
from grid_sphere_plainjoin import SMALL


def ranges():
    q, _, stride = parameters(S, Y, R)
    assert gp.remove(stride, 3)[1] == 2
    assert (9 * R * stride) ** 2 > 4 * q
    # At every central label |j+1/(2Q)| <= (R/2+1)L.
    assert 2 * (1 - (Fraction(1, 2) + Fraction(1, R)) ** 2) * Fraction(
        2, 9
    ) ** 2 > Fraction(1, 16)
    assert 2**81 < 3**52 and 2 * R < 3**15
    assert 12 + 2 + 52 + 15 < 100
    smallest = S - 100
    largest = 2 * S
    assert (smallest - 36) // 7 > 9_900_000
    assert largest // 7 < 20_000_000
    assert 9_900_000 - 4 * 16384 - 2 > 9_000_000
    # The shortest interval is longer than V/3^28, including endpoint losses.
    assert 3**28 > 4 * max(2**14 * 9**6, 64 * R)
    length = S // 2 - 28 - (largest + 6) // 7
    assert length > 14_000_000
    print("Stride mod 3^8, guaranteed interval exponent", int(stride % 3**8), length)


def moments():
    # After the 5th difference: upper bounds on contributions to power 32.
    assert 20_000_000 * 2 + 1 < 2**26
    assert 20_000_000 - 2 * 14_000_000 <= -8_000_000
    assert 35 - 16384 * Fraction(3, 2) < -512 * 32 - 1
    assert 65 - 8_000_000 < -512 * 32 - 1
    assert 3**2 > 2**3
    order = 2**80
    eps = Fraction(1, 2**512)
    count = R // 2
    total = Fraction(0)
    for j in range(16):
        delta = Fraction(1, 2 ** (j + 2))
        leak = 25 / (order * delta**2)
        marginal = 2 * order * eps
        diagonal = (1 + marginal) / (Fraction(9, 5) * delta) + 2 * marginal
        off = 4 * order**2 * eps
        chance = (diagonal / count + off) / (1 - leak) ** 2
        assert chance < Fraction(3, 5) / (delta * count)
        total += 6 * Fraction(1, 4**j) * chance
    # Include all smaller heights and every depth farther from s.
    ceiling = (
        Fraction(144, 5 * count) + Fraction(6, 2**32) + Fraction(24, 27**7)
    ) * Fraction(27, 26)
    assert total < Fraction(144, 5 * count)
    assert ceiling < Fraction(1, 2**16)
    delta = Fraction(1, 64 * R)
    assert 1 / (4 * order * delta**2) < Fraction(1, 100)
    assert (4 * delta + 2 * order * eps) / Fraction(99, 100) < 5 * delta
    assert Fraction(1, 4) - Fraction(1, 100) - 2 * R * 5 * delta > Fraction(1, 16)
    lower = Fraction(3, 160 * 65**2 * R**2)
    assert lower > Fraction(1, 2**62)
    print("Fraction of raw paths, lower and upper", float(lower), float(ceiling))


def root(a, b, level):
    """Lift the unique branch reducing to one, one trit at a time."""
    x, modulus = 1, 3
    for _ in range(1, level):
        correction = -(2 * x * x + a * a + 2 * b * b) // modulus % 3
        x += modulus * correction
        modulus *= 3
    assert (2 * x * x + a * a + 2 * b * b) % modulus == 0
    return x


def check_phases():
    checks = 0
    for level in range(8, 44):
        step = 3 ** ((level + 6) // 7)
        modulus = 3**level
        for a in (1, 2, 7, 10, 17):
            for b in (-18, -3, 0, 3, 12):
                # Interpolate by finite differences. This uses no binomial series.
                row = [root(a, b + k * step, level) for k in range(9)]
                r = row[0]
                for _ in range(6):
                    row = [(u - v) % modulus for v, u in pairwise(row)]
                assert len(set(row)) == 1
                if modulus > 9 * step**6:
                    assert (row[0] * 16 * r**5 + 720 * step**6) % (27 * step**6) == 0
                checks += 1
    print("Reduced polynomial and sixth difference checks", checks)


def small():
    checks = hits = exclusions = 0
    for radius, center, s, top in SMALL:
        if s > 8:
            continue
        q = 3**s
        points = []
        for i in range(-radius, radius, 2):
            t = 1 + 2 * q * (center + 7 * i)
            n = 4 * top * q * q - t * t
            pairs = []
            for y in range(1, isqrt(n // 2) + 1, 2):
                square = n - 2 * y * y
                x = isqrt(square)
                if x * x == square:
                    pairs.extend(((x, y), (-x, y)))
            points.append((t, n, pairs))
        for g in range(1, s + 1):
            modulus = 9**g
            for a in range(1, 20):
                for b in range(-15, 16, 3):
                    if a % 3 == 0 or gcd(a, b) > 1:
                        continue
                    r = root(a, b, 2 * g)
                    rejected = True
                    for t, n, pairs in points:
                        z = r * t % modulus
                        far = 2 * min(z, modulus - z) ** 2 > (a * a + 2 * b * b) * n
                        rejected &= far
                        for x, y in pairs:
                            v = (b * x - a * y) % modulus
                            in_band = (a * x + 2 * b * y) % (3**g) == 0
                            assert in_band == (v == z or v == modulus - z)
                            assert not (in_band and far)
                            checks += 1
                            hits += in_band
                    exclusions += rejected
    print("Signed pair checks, hits and rejected bands", checks, hits, exclusions)


if __name__ == "__main__":
    begin = process_time()
    ranges()
    moments()
    check_phases()
    small()
    print("CPU", process_time() - begin)
