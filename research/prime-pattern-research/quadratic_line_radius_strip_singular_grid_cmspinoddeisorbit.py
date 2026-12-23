"""Canonical relative-unit coordinates and exact parity tables on small grids."""

from collections import Counter, defaultdict
from functools import lru_cache
from itertools import product
from math import isqrt

from quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein import coefficients, factor
from quadratic_line_radius_strip_singular_grid_cmspinoddeistoggle import bar, mul
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswhole import coordinates, trace_dual


BASE = (1, 1, 0, 1)
ONE = (1, 0, 0, 0)


def low(point, modulus):
    return tuple(v % modulus for v in point)


def inverse(point, modulus):
    reciprocal = pow(coordinates(point)[2], -1, modulus)
    return low(tuple(v*reciprocal for v in trace_dual(point)), modulus)


def canonical(point):
    a, b, c, d = point
    return (a+c) % 4 == 1 and (b+d) % 4 == 2 and c % 2 == 0 and d % 2 == 1


def orbit(point):
    for initial in (point, bar(point)):
        value = initial
        for _ in range(3):
            yield value
            yield tuple(-entry for entry in value)
            value = mul(value, (0, 1, 0, 0))


def base_lift(x, y, l):
    modulus = 1 << l
    point = BASE
    for j in range(3, 2*l):
        xx, yy, _ = coordinates(point)
        dx, dy = x-xx, y-yy
        change = dx+dy if j % 2 else dx+2*dy
        value = 1 << (j//2)
        if change & value:
            step = (1, -value, 0, value) if j % 2 else (1, value, 0, 0)
            point = low(mul(point, step), modulus)
    xx, yy, _ = coordinates(point)
    assert (x-xx) % modulus == (y-yy) % modulus == 0 and canonical(point)
    return point


def cycle(step, length, modulus):
    current = ONE
    for i in range(length):
        assert not i or current != ONE
        yield current
        current = low(mul(current, step), modulus)
    assert current == ONE


@lru_cache(None)
def unit_grid(l):
    modulus = 1 << l
    g = low(mul(bar(BASE), inverse(BASE, modulus)), modulus)
    u = low(tuple(-i for i in mul(g, g)), modulus)
    a = (1, 4, 0, 0)
    v = low(mul(a, inverse(bar(a), modulus)), modulus)
    us = list(cycle(u, modulus//2, modulus))
    vs = list(cycle(v, modulus//4, modulus))
    key = {low(mul(x, y), modulus): i+len(us)*j
           for i, x in enumerate(us) for j, y in enumerate(vs)}
    assert len(key) == modulus**2//8
    assert all(low(mul(h, bar(h)), modulus) == ONE for h in key)
    return key


def points(k, d):
    top, stride = 1 << k, 1 << d
    bound = isqrt(4*top//3)
    pairs = defaultdict(list)
    for a, b in product(range(-bound, bound+1), repeat=2):
        if a*a-a*b+b*b < top:
            pairs[a % 4, b % 4].append((a, b))
    for c, f in product((0, 2), (1, 3)):
        for left in pairs[(1-c) % 4, (2-f) % 4]:
            for right in pairs[c, f]:
                point = left+right
                x, y, norm = coordinates(point)
                if not (top//4 <= y < top and y % 3 and (norm+1) % (2*stride) == stride):
                    continue
                assert x % 4 == 1 and x % 3 and y % 2 == 0 and norm > 0
                variants = list(orbit(point))
                assert len(set(variants)) == 12 and sum(map(canonical, variants)) == 1
                assert all(coordinates(row) == (x, y, norm) for row in variants)
                assert sum(((a >> 1) & f & 1) for a, _, _, f in variants) % 2 == 1
                yield point


def ones(word):
    while word:
        first = word & -word
        yield first.bit_length()-1
        word ^= first


def fold(word, l):
    width, height = 1 << (l-1), 1 << (l-2)
    parent = 0
    for pos in ones(word):
        i, j = pos % width, pos//width
        parent ^= 1 << (i % (width//2)+(width//2)*(j % (height//2)))
    return parent


def binary_rank(words):
    pivots = {}
    for word in words:
        while word:
            position = word.bit_length()-1
            if position not in pivots:
                pivots[position] = word
                break
            word ^= pivots[position]
    return len(pivots)


def translation_rank(word, l):
    width, height = 1 << (l-1), 1 << (l-2)
    support = [(pos % width, pos//width) for pos in ones(word)]
    translates = (sum(1 << ((i+a) % width+width*((j+b) % height)) for i, j in support)
                  for a, b in product(range(width), range(height)))
    return binary_rank(translates)


def profile(records, x, y, l):
    mod = 1 << l
    inverse_base = inverse(base_lift(x, y, l), mod)
    tags = unit_grid(l)
    result = 0
    for point in records:
        index = tags[low(mul(point, inverse_base), mod)]
        result ^= 1 << index
    return result


def check(k, d, s, b):
    top, modulus = 1 << k, 1 << d
    step, stride = 3*top//(4 << b), top >> s
    assert step % (3*modulus) == 0 and stride % modulus == 0
    grids = defaultdict(list)
    for point in points(k, d):
        x, y, _ = coordinates(point)
        grids[x % stride, top//4+(y-top//4) % step].append(point)
    actual = Counter(coordinates(row)[:2] for rows in grids.values() for row in rows)
    series = factor(top//2-1)
    expected = Counter()
    for y in range(top//4, top, 2):
        if y % 3 == 0:
            continue
        counts = coefficients(series, y)[0]
        for power, count in counts.items():
            x = 4*power+1
            if (2*y*y-x*x+1) % (2*modulus) == modulus:
                expected[x, y] = count
    assert actual == expected
    stats = Counter()
    tables = defaultdict(lambda: defaultdict(list))
    for y in range(top//4, top//4+step, 2):
        if y % 3 == 0:
            continue
        for x in range(1, stride, 4):
            if (2*y*y-x*x+1) % (2*modulus) != modulus:
                continue
            records = grids[x, y]
            stats["grids"] += 1
            stats["terms"] += len(records)
            stats["odd"] += len(records) % 2
            previous = None
            for l in range(2, d+1):
                word = profile(records, x, y, l)
                assert word.bit_count() % 2 == len(records) % 2
                if previous is not None:
                    assert fold(word, l) == previous
                if len(records) % 2 and not stats["translate", l]:
                    stats["translate", l] = translation_rank(word, l)
                    assert stats["translate", l] == 1 << (2*l-3)
                tables[l][y % (1 << l)].append((previous, word))
                previous = word
    assert stats["grids"] == top*top//(4*modulus*(1 << (s+b)))
    print("Family, grids, contributions, odd", (k, d, s, b),
          stats["grids"], stats["terms"], stats["odd"])
    for l in range(3, d+1):
        summary = Counter()
        for rows in tables[l].values():
            parents, children = zip(*rows)
            parent_rank, child_rank = binary_rank(parents), binary_rank(children)
            assert parent_rank <= child_rank
            summary["parent"] += parent_rank
            summary["fine"] += child_rank
            refinements = defaultdict(set)
            for parent, child in rows:
                refinements[parent].add(child)
                summary["active"] += child.bit_count()
            summary["conflicts"] += sum(len(items) > 1 for items in refinements.values())
            summary["full"] += child_rank == min(len(rows), 1 << (2*l-3))
        print("Width, targets, translate rank, totals", l, len(tables[l]),
              stats["translate", l], dict(summary))


if __name__ == "__main__":
    for parameters in ((7, 4, 3, 1), (8, 5, 3, 1), (9, 6, 3, 1), (8, 4, 3, 1),
                       (10, 4, 3, 1), (10, 6, 4, 2)):
        check(*parameters)
