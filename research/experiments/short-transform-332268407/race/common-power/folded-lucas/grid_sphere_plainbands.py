"""Check all bounded rational rotations on the fixed ordinary prime grid."""

from math import gcd, isqrt
from time import process_time

import gmpy2 as gp
from flint import arb, ctx, fmpz_mat

from grid_sphere_plain import DRAW, R, S, Y, digest, draw, parameters
from grid_sphere_plainjoin import SMALL
from grid_sphere_threeproof import lift

G = 3 * S // 4 + 132
HEIGHT = 2**131
SCALE = 2**464
ERROR = R + 2 + SCALE // (2 * 3**264)


def projection():
    """Compute the two rounded fractions once for the whole grid."""
    q, wheel, stride = parameters(S, Y, R)
    state = gp.random_state(DRAW)
    center, top = draw(q, wheel, stride, R, lambda n: gp.mpz_random(state, n))
    assert (
        digest(center)
        == "9ce3a5b8f3eace5816b308270b1f9dec386a3d5fb1843ab6d3085f03a50743bc"
    )
    assert (
        digest(top)
        == "580acbe10904fd11fdeb2ac7fc101d1d3d17533b83de1e1eecbc8fd22b61429e"
    )
    assert 8 * top < q and 3 * stride <= 8 * center < 5 * stride
    assert (R * stride) ** 2 <= top < (R * stride) ** 2 + R * stride**2 // 4
    assert (8 * R * stride) ** 2 > q
    assert S % 4 == 0 and 2 * G == 3 * S // 2 + 264 and G <= S
    root, modulus = lift(2 * G)
    assert modulus == gp.mpz(3) ** (2 * G)
    assert 0 < root < modulus and (2 * root**2 + 1) % modulus == 0
    # The two terms containing Q need only the low digits of the root.
    small = gp.divexact(modulus, q)
    step = 2 * root % small
    origin = (root + q * (step * center % small)) % modulus
    delta = step * stride % small
    a = int(SCALE * origin // modulus)
    b = int(SCALE * delta // small)
    # Check the floors using the original t and increment at full precision.
    for coordinate, rounded in ((1 + 2 * q * center, a), (2 * q * stride, b)):
        actual = SCALE * (root * coordinate % modulus)
        assert rounded * modulus <= actual < (rounded + 1) * modulus
    return a, b


def find_certificate(a, b):
    basis = fmpz_mat([[SCALE, 0, 0], [0, SCALE * R, 0], [a, b * R, ERROR]])
    _, transform = basis.lll(transform=True)
    return [(-int(u), -int(v), int(w)) for u, v, w in transform.tolist()]


def verify(a, b, rows):
    """Only integer arithmetic and three rows are needed after the two floors."""
    (u, v, w), (d, e, f), (h, j, k) = rows
    det = u * (e * k - f * j) - v * (d * k - f * h) + w * (d * j - e * h)
    assert det
    ratios = []
    for u, v, w in rows:
        weight = abs(w * a - u * SCALE) + R * abs(w * b - v * SCALE) + abs(w) * ERROR
        assert HEIGHT * weight < SCALE
        ratios.append(HEIGHT * weight / SCALE)
    print("Determinant and bounds relative to scale", det, ratios)


def coverage():
    ctx.prec = 128
    bit = arb(3).log() / arb(2).log()
    assert 4 * HEIGHT**2 < 2**G
    # m = 1 mod 3 in [2^64,2^65), n = 3v in [1,2^63].
    size = (2**65 - 2) // 3 - (2**64 - 2) // 3
    stop = 2**63 // 3
    assert (2**65) ** 2 + 2 * (2**63) ** 2 < HEIGHT
    assert arb(stop).log() < 44
    assert 2 * (size * stop // 4 - 44 * stop) > 2**122
    assert 122 + (S - G + 1) * bit > 27682655
    assert 3 * 8 * 2**14 * 3 // 2 < 2**20
    assert 20 - S * bit / 2 < -55365462
    print("Lower bound on log2 of excluded words per seed", 122 + (S - G + 1) * bit)


def directions():
    """Enumerate primitive reduced directions by integer squares, without parameters."""
    for z in range(1, 101):
        if z % 3 == 0:
            continue
        for b in range(-3 * (z // 3), z + 1, 3):
            square = z * z - 2 * b * b
            if square <= 0:
                continue
            a = isqrt(square)
            if a * a == square and gcd(a, b) == 1:
                yield a, b, z


def small():
    rotations = list(directions())
    checks = hits = ruled_out = 0
    for radius, center, s, top in SMALL:
        if s > 8:
            continue
        q = 3**s
        for i in range(-radius, radius):
            t = 1 + 2 * q * (center + 7 * i)
            n = 4 * top * q * q - t * t
            points = []
            for y in range(1, isqrt(n // 2) + 1, 2):
                square = n - 2 * y * y
                x = isqrt(square)
                if x * x == square:
                    points.append((x, y))
            for g in range(1, s + 1):
                root, modulus = map(int, lift(2 * g))
                for a, b, z in rotations:
                    residue = z * root * t % modulus
                    far = 2 * min(residue, modulus - residue) ** 2 > z * z * n
                    ruled_out += far
                    for x, y in points:
                        u = a * x + 2 * b * y
                        v = b * x - a * y
                        actual = u % (3**g) == 0
                        predicted = (v - residue) % modulus == 0 or (
                            v + residue
                        ) % modulus == 0
                        assert actual == predicted and not (actual and far)
                        checks += 1
                        hits += actual
    print(
        "Directions, comparisons, hits, exclusions",
        len(rotations),
        checks,
        hits,
        ruled_out,
    )


if __name__ == "__main__":
    begin = process_time()
    a, b = projection()
    print("Floors", a, b)
    rows = find_certificate(a, b)
    print("Certificate", *rows, sep="\n")
    verify(a, b, rows)
    coverage()
    print("Full CPU", process_time() - begin)
    small()
    print("Total CPU", process_time() - begin)
