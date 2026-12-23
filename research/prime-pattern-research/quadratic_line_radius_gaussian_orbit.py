"""Exhaust global Gaussian isometries using Gram matrices of signed triples."""

from collections import Counter
from itertools import product
from math import gcd, isqrt


def positive_points(k, u):
    x_scale = 1 << (2*k + 1)
    radius = x_scale - 1
    for t in range(1, isqrt(radius*radius // x_scale)//u + 1, 2):
        remainder = radius*radius - x_scale*(u*t)**2
        for y in range(1, isqrt(remainder)//4 + 1, 2):
            x = isqrt(remainder - 16*y*y)
            if x % 2 and x*x + 16*y*y == remainder:
                yield x, y, (2 << k)*u*t


def rotate(x, y, z):
    return x + 4*y, x - 4*y, z


def dot(a, b):
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]


def signature(points, a, b, c):
    return {(dot(p, a), dot(p, b), dot(p, c)) for p in points}


def isometries(positive, points, stats):
    x, y, z = positive[0]
    initial = rotate(x, y, z)
    second = rotate(-x, y, z)
    third = rotate(x, -y, z)
    target = signature(points, initial, second, third)
    assert len(target) == len(points)
    ab, ac, bc = dot(initial, second), dot(initial, third), dot(second, third)
    accepted = []
    for triple in positive:
        a = rotate(*triple)
        images_b = [p for p in points if dot(p, a) == ab]
        images_c = [p for p in points if dot(p, a) == ac]
        for b, c in product(images_b, images_c):
            if dot(b, c) != bc:
                continue
            stats["normalized Gram triples"] += 1
            if signature(points, a, b, c) == target:
                accepted.append((a, b, c))
    assert accepted == [(initial, second, third)]
    stats["isometries"] += 8*len(accepted)


def planted(positive, points, stats):
    first = rotate(*positive[0])
    other = next((rotate(*p) for p in positive if p[2] != first[2]), None)
    if other is None:
        return
    normal = tuple(a-b for a, b in zip(first, other))
    norm = dot(normal, normal)

    def scaled_image(p):
        multiplier = 2*dot(p, normal)
        return tuple(norm*a - multiplier*b for a, b in zip(p, normal))

    assert scaled_image(first) == tuple(norm*a for a in other)
    assert scaled_image(other) == tuple(norm*a for a in first)
    scaled = {tuple(norm*a for a in p) for p in points}
    assert any(scaled_image(p) not in scaled for p in points)
    assert (2*norm - 4*normal[2]**2) % norm != 0
    stats["partial reflections"] += 1


def unit_rows(stats):
    for denominator in range(1, 33):
        for a, b in product(range(-denominator, denominator+1), repeat=2):
            square = denominator**2 - a*a - b*b
            if square < 0 or isqrt(square)**2 != square:
                continue
            root = isqrt(square)
            for c in {root, -root}:
                if gcd(a, b, c, denominator) != 1:
                    continue
                stats["unit rows"] += 1
                assert denominator % 2 == 1
                if (a+b) % 2 == 0 and (2*c) % denominator == 0:
                    assert a == b == 0 and abs(c) == denominator
                    stats["admissible rows"] += 1


if __name__ == "__main__":
    counts = Counter()
    unit_rows(counts)
    for k, u in product((4, 5, 6), range(1, 12, 2)):
        full = list(positive_points(k, u))
        primitive = [p for p in full if gcd(p[0], p[1]) == 1]
        for name, positive in (("all", full), ("primitive", primitive)):
            counts[name + " positive"] += len(positive)
            if not positive:
                counts[name + " empty"] += 1
                continue
            counts[name + " nonempty"] += 1
            points = {rotate(a*x, b*y, c*z) for x, y, z in positive
                      for a, b, c in product((-1, 1), repeat=3)}
            assert len(points) == 8*len(positive)
            assert {dot(p, p) for p in points} == {2*((2 << (2*k))-1)**2}
            isometries(positive, points, counts)
            planted(positive, points, counts)
    assert counts["partial reflections"] > 0
    print(dict(counts))
