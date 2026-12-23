"""Count an entire prime-search line by adding its address to the lift."""

from itertools import product
from math import gcd, isqrt, prod
from random import Random
from time import process_time

from flint import fmpz, fmpz_mat

from grid_sphere_square import base, decision, select


def directions(b, power, primes):
    """Stream the roots of the norm equation modulo 3^power times the wheel."""
    pieces = []
    for p in primes:
        pairs = []
        for x in range(p):
            square = (b - x * x) * pow(2, -1, p) % p
            if not square:
                pairs.append((x, 0))
            elif pow(square, (p - 1) // 2, p) == 1:
                y = int(fmpz(square).sqrtmod(p))
                pairs.extend(((x, y), (x, p - y)))
        pieces.append(pairs)

    # The ternary component has x = 0 mod 3 and two simple roots for y.
    mod = 3**power
    modulus = mod * prod(primes)
    weights = []
    for p in (mod, *primes):
        other = modulus // p
        weights.append(other * pow(other, -1, p))
    for x in range(0, mod, 3):
        square = (b - x * x) * pow(2, -1, mod) % mod
        root = pow(square, (3 ** (power - 1) + 1) // 2, mod)
        assert root * root % mod == square
        for choice in product(((x, root), (x, mod - root)), *pieces):
            u = (
                sum(w * pair[0] for w, pair in zip(weights, choice, strict=True))
                % modulus
            )
            v = (
                sum(w * pair[1] for w, pair in zip(weights, choice, strict=True))
                % modulus
            )
            yield u + (u % 2 == 0) * modulus, v + (v % 2 == 0) * modulus


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def cross(a, b):
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def shift(a, k, b):
    return (a[0] + k * b[0], a[1] + k * b[1], a[2] + k * b[2])


def interval(a, b, c):
    """Integer k satisfying a*k^2 + 2*b*k + c <= 0, for positive a."""
    discriminant = b * b - a * c
    if discriminant < 0:
        return range(0)
    width = isqrt(discriminant)
    return range(-((width + b) // a), (width - b) // a + 1)


def ball(point, rows, radius2, visits):
    """Project onto a normal, then a plane, then test exact distances."""
    first, second, third = rows
    normal = cross(first, second)
    det = dot(third, normal)
    area2 = dot(normal, normal)
    length2 = dot(first, first)
    assert 4 * area2 >= length2**2 and 4 * det**2 * length2 >= area2**2
    height = dot(point, normal)
    for i in interval(det**2, det * height, height**2 - area2 * radius2):
        visits[0] += 1
        outer = shift(point, i, third)
        side = cross(first, outer)
        for j in interval(
            area2, dot(side, normal), dot(side, side) - radius2 * length2
        ):
            visits[1] += 1
            inner = shift(outer, j, second)
            for k in interval(length2, dot(first, inner), dot(inner, inner) - radius2):
                visits[2] += 1
                yield shift(inner, k, first)


def cell(x, z, modulus, height, width, shift_index, offsets, visits):
    """x*u + 2z*w = offset + shift_index*i mod modulus, for all offsets."""
    g = gcd(x, modulus)
    m = modulus // g
    inv_x = pow(x // g, -1, m)
    inv_z = pow(2 * z, -1, g)

    def solve(d):
        w = d * inv_z % g
        u = (d - 2 * z * w) // g * inv_x % m
        return u, w

    u, w = solve(shift_index)
    matrix = fmpz_mat(
        [
            [m * width, 0, 0],
            [(-2 * z * inv_x % m) * width, g * width, 0],
            [u * width, w * width, height],
        ]
    )
    reduced = matrix.lll(gram="exact")
    rows = [tuple(2 * int(v) for v in row) for row in reduced.tolist()]
    for line, offset in enumerate(offsets):
        u, w = solve(offset)
        center = ((2 * u - height) * width, (2 * w - height) * width, -height * width)
        for p, q, r in ball(center, rows, 3 * (height * width) ** 2, visits):
            i = (r // height + width) // 2
            left = (p // width + height) // 2
            right = (q // width + height) // 2
            if 0 <= i < width and 0 <= left <= height and 0 <= right <= height:
                yield line, i, left, right


def table(b, power, primes, extra, starts, slope, widths):
    """Reduced replay. A single basis per root handles all lines and indices."""
    m = 3**power * prod(primes)
    modulus = m * 3**extra
    if power < 1 or not 0 <= extra <= power or b % 24 != 11 or gcd(b, m) != 1:
        raise ValueError("Require a unit B = 11 mod 24 and 0 <= extra <= power")
    step = 8 * m**2
    width = max(widths)
    maximum = b + step * max(
        y + (t - 1) * slope for y, t in zip(starts, widths, strict=True)
    )
    height = isqrt(maximum) // (2 * modulus) + 1
    counts = [[0] * t for t in widths]
    cells = tests = 0
    visits = [0, 0, 0]
    scale = step // (4 * modulus)
    for x, z in directions(b, power + extra, primes):
        cells += 1
        constant, rest = divmod(b - x * x - 2 * z * z, 4 * modulus)
        assert not rest
        offsets = [constant + scale * y for y in starts]
        for line, i, left, right in cell(
            x, z, modulus, height, width, scale * slope, offsets, visits
        ):
            if i >= widths[line]:
                continue
            a = x + 2 * modulus * left
            c = z + 2 * modulus * right
            target = b + step * (starts[line] + i * slope)
            diff = a * a + 2 * c * c - target
            assert diff % (8 * modulus**2) == 0
            tests += 1
            counts[line][i] += diff == 0
    return counts, cells, visits, tests


def replay():
    rng = Random(2813092)
    for s, primes, length, width, extra in (
        (6, (7,), 16, 16, 0),
        (6, (7,), 16, 16, 1),
        (6, (7,), 16, 16, 2),
        (8, (7,), 2048, 8, 1),
        (8, (5, 7), 32, 16, 1),
    ):
        q = 3**s
        power = s // 2
        wheel = prod(primes)
        step = 8 * q * wheel**2
        b = int(base(q, wheel**2, wheel, 7, rng.randrange))
        widths = (width, width // 2, width // 4)
        slope = length + rng.randrange(max(2, length // 16))
        starts = rng.sample(range(length // 2, length), len(widths))
        begin = process_time()
        counts, cells, visits, tests = table(
            b, power, primes, extra, starts, slope, widths
        )
        elapsed = process_time() - begin
        inputs = [
            [b + step * (y + i * slope) for i in range(t)]
            for y, t in zip(starts, widths, strict=True)
        ]
        begin = process_time()
        flags = [[bool(fmpz(n).is_prime()) for n in row] for row in inputs]
        direct = process_time() - begin
        begin = process_time()
        answers = {}
        for j, row in enumerate(inputs):
            value = 0
            for i, n in enumerate(row):
                assert decision(n, s) == flags[j][i]
                assert not flags[j][i] or counts[j][i] % 2
                value ^= counts[j][i] % 2
                answers[starts[j] + i * slope] = value
        result = select(answers.__getitem__, starts, slope, widths)
        expected = next((j for j, row in enumerate(counts) if sum(row) % 2), None)
        chosen = None
        if result is None:
            assert expected is None
        else:
            line, index = result
            assert line == expected and counts[line][index.start] % 2
            chosen = inputs[line][index.start], flags[line][index.start]
        print("Grid", s, wheel, extra, b, starts, slope, "selection", chosen)
        print(
            "Cells, nodes, checks, pairs, primes",
            cells,
            visits,
            tests,
            sum(map(sum, counts)),
            sum(map(sum, flags)),
        )
        print(
            "CPU shared, FLINT, proof checks", elapsed, direct, process_time() - begin
        )
        yield inputs, counts, answers, starts, slope


if __name__ == "__main__":
    list(replay())
