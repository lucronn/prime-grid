"""Residue tags, Frobenius descent and local series for the signed norm grid."""

from collections import Counter, defaultdict
from functools import cache
from itertools import product
from math import gcd, isqrt

from quadratic_line_radius_strip_singular_grid_cmspintail import factors
from quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein import coefficients, factor
from quadratic_line_radius_strip_singular_grid_cmspinoddeistoggle import (
    bar, coordinates, divide, generators, mul, other,
)


ONE = (1, 0, 0, 0)


@cache
def rep(g, n):
    """Remove sixth roots of unity by direct rotation."""
    choices = []
    for _ in range(3):
        for sign in (1, -1):
            choices.append(tuple(sign*x % n for x in g))
        a, b, c, d = g
        g = -b, a-b, -d, c-d
    return min(choices)


def tag(g, n):
    inverse = pow(coordinates(g)[2], -1, n)
    numerator = mul(mul(g, g), other(mul(g, bar(g))))
    return rep(tuple(x*inverse % n for x in numerator), n)


def times(g, h, n):
    return rep(mul(g, h), n)


def xor_push(tags, image):
    result = set()
    for u in tags:
        result.symmetric_difference_update((image(u),))
    return result


def lifts(fiber, x, y, n):
    result = []
    for g in fiber:
        for delta in product((0, n//2), repeat=4):
            h = tuple(a+b for a, b in zip(g, delta))
            xx, yy, _ = coordinates(h)
            if (xx-x) % n == (yy-y) % n == 0:
                result.append(h)
    assert len(result) == 3*n*n//2
    return result


def local_groups():
    targets = [(-1, 1), (1, 2), (5, 4)]
    data = {xy: [(0, 0, 0, 0)] for xy in targets}
    for n in (2, 4, 8, 16, 32):
        for x, y in targets:
            data[x, y] = lifts(data[x, y], x, y, n)
        group = {rep(g, n) for g in data[-1, 1]}
        assert len(group) == (2 if n == 2 else n*n//4)
        if n == 2:
            continue
        lower = defaultdict(set)
        for u in group:
            lower[rep(u, n//2)].add(times(u, u, n))
        assert all(len(v) == 1 for v in lower.values())
        assert len(set().union(*lower.values())) == len(lower)
        print("Modulus, classes, squares", n, len(group), len(lower))
        if n == 4:
            root = tag((1, 0, 0, 1), 4)
            odd = {root, rep(bar(root), 4)}
            assert root in group and len(odd) == 2
            assert times(root, root, 4) != rep(ONE, 4)
            continue
        for xy in targets[1:]:
            tags, coarse = defaultdict(set), defaultdict(set)
            for g in data[xy]:
                u = tag(g, n)
                assert u in group and rep(u, 4) in odd
                assert tag(bar(g), n) == rep(bar(u), n)
                prefix = rep(g, n//2)
                tags[u].add(prefix)
                coarse[rep(u, n//2)].add(prefix)
            assert all(len(v) == 1 for v in tags.values())
            assert len(tags) == len(set().union(*tags.values())) == (n//4)**2
            assert all(len(v) == (2 if n == 8 else 4) for v in coarse.values())
            print("Target, modulus, full tags, one digit short", xy, n, len(tags), len(coarse))
    return odd


def local_marker(x, y):
    """Count the odd prime-ideal exponents using absolute norm and content."""
    common = dict(factors(gcd(x, y)))
    odd = []
    for p, e in factors(2*y*y-x*x):
        least = common.get(p, 0)
        if p % 8 in (1, 7):
            powers = [(p, least), (p, e-least)]
        else:
            assert e == 2*least
            powers = [(p*p, least)]
        odd.extend((norm, v) for norm, v in powers if v % 2)
    return len(odd) == 1 and odd[0][0] % 24 == 7 and odd[0][1] % 4 == 1


def local_series(x, y, places):
    """Full group-ring product for the ideals supported on the supplied places."""
    alpha = (y, 0, x+y, 0)
    result = {rep(ONE, 16)}
    for _, pi in places:
        beta = mul(pi, bar(pi))
        e = 0
        while (value := divide(alpha, beta)) is not None:
            alpha = value
            e += 1
        if not e:
            continue
        where = tag(pi, 16)
        powers = [rep(ONE, 16)]
        for _ in range(e):
            powers.append(times(powers[-1], where, 16))
        factor_tags = [times(powers[a], bar(powers[e-a]), 16) for a in range(e+1)]
        result = xor_push(product(result, factor_tags), lambda pair: times(*pair, 16))
    assert coordinates(alpha)[2] == 1
    return result


def integer_fibers(t):
    """Exactly one representative per six rotations, keeping both conjugate ideals."""
    limit = isqrt(4*t//3)
    terms = range(-limit, limit+1)
    first = [(a, b) for a, b in product(terms, repeat=2)
             if a > 0 and a % 2 and not b % 2 and a*a-a*b+b*b < t]
    second = [(c, d) for c, d in product(terms, repeat=2)
              if d % 2 and c*c-c*d+d*d < t]
    result = defaultdict(list)
    for ha, hb in product(first, second):
        g = ha+hb
        x, y, _ = coordinates(g)
        if t//4 <= y < t and y % 3 and x % 4 == 1:
            result[x, y].append(g)
    return result


def grid(k, d, s, b, odd):
    t, modulus, q, bands = 1 << k, 1 << d, 1 << s, 1 << b
    step, stride = 3*t//(4*bands), t//q
    assert step % 16 == stride % 16 == 0
    series, direct, places = factor(t//2-1), integer_fibers(t), generators()
    stats = Counter()
    for base in range(t//4, t//4+step, 2):
        if base % 3 == 0:
            continue
        rows = [coefficients(series, base+step*j)[0] for j in range(bands)]
        for address in range(1, stride, 4):
            if (2*base*base-address*address+1) % (2*modulus) != modulus:
                continue
            stats["grids"] += 1
            tree = defaultdict(set)
            markers = Counter()
            for j in range(bands):
                y = base+step*j
                for i in range(-2*q, 2*q):
                    x = address+stride*i
                    n = 2*y*y-x*x
                    if n <= 0 or not x % 3:
                        continue
                    count = rows[j][(x-1)//4]
                    assert len(direct[x, y]) == 2*count
                    assert local_marker(x, y) == count % 2
                    stats["slots"] += 1
                    stats["ideals"] += 2*count
                    stats["common"] += gcd(x, y) > 1
                    poly = xor_push(direct[x, y], lambda g: tag(g, 16))
                    if all(p in (5, 7, 31, 73) for p, _ in factors(n)):
                        assert local_series(x, y, places) == poly
                        stats["full products"] += 1
                        stats["repeated prime"] += any(e > 1 for _, e in factors(n))
                    label = j+bands*(i % (4*q))
                    for depth in range(s+b+3):
                        key = depth, label % (1 << depth)
                        tree[key] ^= poly
                        markers[key] += count
            for key, poly in tree.items():
                first = xor_push(poly, lambda u: times(u, u, 16))
                second = xor_push(first, lambda u: times(u, u, 16))
                expected = odd if markers[key] % 2 else set()
                assert xor_push(poly, lambda u: rep(u, 4)) == expected
                assert bool(second) == bool(expected) and len(second) == len(expected)
                assert not xor_push(second, lambda u: times(u, u, 16))
                stats["nodes"] += 1
                stats["odd"] += bool(expected)
                stats["nonempty cancellation"] += bool(poly) and not expected
    assert min(stats.values()) > 0
    print("K, grid checks", k, dict(stats))


if __name__ == "__main__":
    orientation = local_groups()
    grid(7, 4, 3, 1, orientation)
    grid(8, 3, 4, 2, orientation)
