"""Odd projection and cyclic geometric response on two small wheel laws."""

from collections import Counter, defaultdict
from functools import reduce
from math import gcd
from operator import xor

from quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein import coefficients, factor
from theta_decode import Field, powers


def orbits(order):
    remaining = set(range(order))
    while remaining:
        first = min(remaining)
        current, degree = first, 0
        while current in remaining:
            remaining.remove(current)
            degree += 1
            current = 2*current % order
        assert current == first
        yield first, degree


def trace(field, value, degree):
    result = 0
    for _ in range(degree):
        result ^= value
        value = field.mul(value, value)
    return result


def starts(t, wheel):
    heights = [y for y in range(t//4, 5*t//8, 2) if y % 3]
    for y in heights[:4]+heights[-4:]:
        accepted = [x for x in range(1, t//4, 4)
                    if (2*y*y-x*x+1) % 16 == 8 and gcd(2*y*y-x*x, wheel) == 1]
        yield y, accepted[0]
        yield y, accepted[-1]


def phased(section, phase, circle, length):
    out = defaultdict(int)
    for exponent in section:
        out[exponent % length] ^= circle[phase*exponent % len(circle)]
    return out


def factor_sections(field, series, height, beta, divisor, circle, length):
    """Multiply matched sections inside the cyclic ring at each orbit representative."""
    images = {key: [0]*length for key in orbits(len(circle))}
    for j in range(height//3+1):
        first, second = defaultdict(list), defaultdict(list)
        for power, _ in series.get(height-3*j, ()):
            quotient, residue = divmod(power-beta, divisor)
            first[residue].append(quotient)
        for power, _ in series.get(j, ()):
            quotient, residue = divmod(3*power, divisor)
            second[residue].append(-quotient)
        for residue in first.keys() & second.keys():
            for (phase, _), image in images.items():
                left = phased(first[residue], phase, circle, length)
                right = phased(second[residue], phase, circle, length)
                for i, a in left.items():
                    for k, b in right.items():
                        image[(i+k) % length] ^= field.mul(a, b)
    return images


def response(field, point, row):
    length = len(row)
    weights = powers(field, point, length+1)
    scale = 1 ^ weights[length]
    inverse = field.inverse(point)
    value = reduce(xor, (field.mul(a, c) for a, c in zip(weights, row)), 0)
    out = []
    for coefficient in row:
        out.append(value)
        value = field.mul(inverse, value ^ field.mul(scale, coefficient))
    assert value == out[0]
    return out


def interval(field, point, cyclic, v, w):
    n = len(cyclic)
    value = cyclic[v % n] ^ field.mul(field.power(point, w-v), cyclic[w % n])
    return field.mul(value, field.inverse(1 ^ field.power(point, n)))


def replay(wheel):
    q, order, t = 4, 17, wheel*64
    length = 4*q
    field = Field(8)
    point = field.generator(order)
    circle = powers(field, point, order)
    assert field.power(point, 16) == field.inverse(point)
    assert list(orbits(order)) == [(0, 1), (1, 8), (3, 8)]
    assert next(d for d in range(1, 18) if pow(256, d, 17**2) == 1) == 17
    step = t//(4*q)
    series = factor(t//2-1)
    stats = Counter()
    for base, start in starts(t, wheel):
        rank = actual = expected = 0
        beta = (start-1)//4
        for y in (base, base+3*t//8):
            row = coefficients(series, y)[0]
            images = factor_sections(field, series, y//2-1, beta, step//order, circle, length)
            selected = [0]*length
            wrong = [0]*length
            for (_, degree), image in images.items():
                weighted = response(field, point, image)
                for j in range(length):
                    selected[j] ^= trace(field, image[j], degree)
                    wrong[j] ^= trace(field, weighted[j], degree)
            for i in range(-2*q, 2*q):
                assert selected[i] == row[beta+i*step] % 2
                stats["positions"] += 1
            full = response(field, point, selected)
            short = response(field, point, [selected[j] ^ selected[j+2*q] for j in range(2*q)])
            omitted = response(field, point, images[0, 1])
            reverse = response(field, point, [selected[-j] for j in range(length)])
            for j, value in enumerate(full):
                mirror = field.mul(field.power(point, 1-length), reverse[(1-j) % length])
                assert field.power(value, 16) == mirror
                stats["conjugates"] += 1
            for v in range(-q, q):
                direct = 0
                for w in range(v+1, q+1):
                    if row[beta+(w-1)*step] % 2:
                        direct ^= circle[(w-1-v) % order]
                    assert interval(field, point, full, v, w) == direct
                    stats["intervals"] += 1
                    for label, bad in (("no odd projection", omitted), ("short", short),
                                       ("weighted trace", wrong)):
                        stats[label] += int(interval(field, point, bad, v, w) != direct)
            indices = []
            for i in range(-q, q):
                x = start+4*step*i
                if abs(x) < y and t*t//8 <= 2*y*y-x*x < t*t:
                    indices.append(i)
            while indices:
                v = indices.pop(0)
                w = v+1
                while indices and indices[0] == w:
                    indices.pop(0)
                    w += 1
                piece = interval(field, point, full, v, w)
                actual ^= field.mul(circle[rank], piece)
                for j in range(v, w):
                    if row[beta+j*step] % 2:
                        expected ^= circle[rank]
                    rank += 1
                stats["runs"] += 1
        assert actual == expected and rank <= order
        stats["grids"] += 1
    assert stats["no odd projection"] and stats["short"] and stats["weighted trace"]
    print(wheel, dict(stats))


if __name__ == "__main__":
    replay(17)
    replay(85)
