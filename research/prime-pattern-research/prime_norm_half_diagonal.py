"""Check diagonal transport, sparse affine detectors and actual boundary queries."""

from collections import Counter, defaultdict
from itertools import combinations, product
from math import comb, gcd

from prime_norm_half_quotient import local, ord2, parity, regular


def collinear(points):
    if len(points) < 3:
        return True
    (x, y), (u, v) = points[:2]
    return all((u-x)*(b-y) == (v-y)*(a-x) for a, b in points[2:])


def affine_lines():
    stats = Counter()
    for m, width in ((16, 2), (32, 3)):
        assert 2*width**2 < m
        for a, b in product(range(m), repeat=2):
            if (a | b) % 2 == 0:
                continue
            for side in (width, m//2):
                levels = defaultdict(list)
                for x, y in product(range(side+1), repeat=2):
                    levels[(a*x+b*y) % m].append((x, y))
                bad = sum(not collinear(group) for group in levels.values())
                if side == width:
                    assert not bad
                    stats["primitive forms"] += 1
                    stats["classes"] += len(levels)
                else:
                    stats["wide failures"] += bad
        points = [(x, y) for x, y in product(range(width+1), repeat=2) if (x+y) % 2 == 0]
        assert not collinear(points)
        stats["imprimitive failures"] += 1
    assert stats["wide failures"]
    print("affine", dict(stats))


def sparse():
    stats = Counter()
    for size in (1, 2, 3):
        for powers in combinations(range(7), size):
            for coeffs in product((-2, -1, 1, 2), repeat=size):
                ties = 0
                for v in range(-2, 3):
                    values = [ord2(c)+v*i for i, c in zip(powers, coeffs)]
                    scale = min(values)
                    tie = values.count(scale) > 1
                    ties += tie
                    for sign in (-1, 1):
                        poly = [0]*(max(powers)+1)
                        for i, c in zip(powers, coeffs):
                            poly[i] = sign**i*c*2**(v*i-scale+1)
                        degree = local(poly, 1, 4)
                        assert degree <= 2*size-2
                        assert tie or degree == 0
                        stats["branches"] += 1
                        stats["varying"] += degree > 0
                        stats["negative varying"] += v < 0 and degree > 0
                assert ties < size
                stats["polynomials"] += 1
    # High exponents with deep cancellation. Work in the ordinary
    # monomial basis after expanding (x^m−1)^2 only into three terms.
    for m in (8, 16, 32, 64, 128):
        for sign in (-1, 1):
            terms = [(0, 1), (m, -2), (2*m, 1)]
            values = [sum(c*sign**i*comb(i, j)*4**j for i, c in terms)
                      for j in range(2*m+1)]
            content = min(ord2(x) for x in values if x)
            assert max(j for j, x in enumerate(values) if x and ord2(x) == content) == 2
            stats["repeated high roots"] += 1
    assert stats["negative varying"]
    print("sparse", dict(stats))


def stair(step, rise, swap, start, stop):
    """Repeat a horizontal then vertical staircase along the primitive direction."""
    edges = []
    for j in range(start, stop):
        point = (j*step, j*rise)
        for direction in [(1, 0)]*step+[(0, 1 if rise > 0 else -1)]*abs(rise):
            following = tuple(a+b for a, b in zip(point, direction))
            u, v = (point[::-1], following[::-1]) if swap else (point, following)
            origin = tuple(max(a, b) for a, b in zip(u, v))
            edges.append((origin, int(u[1] != v[1]), u, v))
            point = following
    return edges


def paths():
    stats = Counter()
    for h in range(1, 6):
        for k in range(-h, h+1):
            if gcd(h, k) > 1:
                continue
            for swap, start in product((False, True), (-24, 0)):
                edges = stair(h, k, swap, start, 24)
                axis = int(swap)
                incidence = Counter(p for _, _, u, v in edges for p in (u, v))
                odd = [p for p in incidence if incidence[p] % 2]
                assert len(odd) == 2
                intercepts = {h*p[1-axis]-k*p[axis] for p, _, _, _ in edges}
                assert len(intercepts) <= h+abs(k)
                flux = Counter(p[axis] for p, direction, _, _ in edges if direction == axis)
                for x in range(1, 8*h+1):
                    assert flux[x] == 1 and flux[x-8*h] == (start < 0)
                    stats["cut pairs"] += 1
                assert sum(-8*h <= p[axis] < 8*h for p in odd) == (start == 0)
                stats["truncations" if start == 0 else "through"] += 1
    # Origins can touch at endpoints even if neither lies on the other's line.
    shifts = ((0, 0), (-1, 0), (0, -1))
    for slope in (-2, -1, 0, 1, 2):
        for other in (-2, -1, 0, 1, 2):
            if slope == other:
                continue
            first = {(j, slope*j) for j in range(-12, 13)}
            second = {(j, other*j+1) for j in range(-12, 13)}

            def incident(line):
                return {(x+a, y+b) for x, y in line for a, b in shifts}

            common = incident(first) & incident(second)
            assert len(common) <= 9
            stats["missed contacts"] += len(common-(first & second))
    assert stats["missed contacts"]
    print("paths", dict(stats))


def bit(detector, x, y):
    a, b, c, modulus = detector
    return parity(*regular(a*x+b*y+c, modulus))


def logic(bits):
    a, b, c = bits
    return (a & b) ^ c


def evaluate(detectors, x, y):
    return logic([bit(f, x, y) for f in detectors])


def varies(detector, x, y, axis, step):
    a, b, c, modulus = detector
    slope = (a, b)[axis]
    if not slope:
        return False
    center = a*x+b*y+c
    half = modulus//2
    return (local((half, 1), center, step*slope) > 0 or
            local((half**2, -half, 1), center, step*slope) > 0)


def side_sum(detectors, left, bottom, axis, length, stats):
    nodes = calls = answer = 0
    todo = [(left, bottom, 1)]
    while todo:
        x, y, step = todo.pop()
        nodes += 1
        if step == length:
            answer ^= evaluate(detectors, x, y)
            calls += 1
        elif any(varies(f, x, y, axis, step) for f in detectors):
            todo.append((x, y, 2*step))
            todo.append((x+step*(1-axis), y+step*axis, 2*step))
    degree = 3*len(detectors)
    assert calls <= 2*degree
    assert nodes <= 1+2*degree*(length.bit_length()-1)
    stats["nodes"] += nodes
    stats["boundary evaluations"] += calls
    stats["all edge locations"] += length
    return answer


def boundaries():
    stats = Counter()
    forms = [(1, 1, 0, 16), (1, -1, 1, 32), (0, 2, -2, 8), (-4, 4, 1, 16),
             (1, 0, 0, 32), (6, 3, -9, 64), (2, -3, 0, 16), (1, 2, -8, 64)]
    for width, height in ((8, 16), (32, 16)):
        for j, (left, bottom) in product(range(len(forms)), ((-5, -3), (0, 0), (1, 7))):
            horizontal = [forms[(j+h) % len(forms)] for h in (0, 1, 2)]
            vertical = [forms[(j+h) % len(forms)] for h in (3, 5, 7)]
            answer = dense = 0
            for x in (left, left+width):
                answer ^= side_sum(horizontal, x, bottom, 1, height, stats)
                for y in range(bottom, bottom+height):
                    dense ^= evaluate(horizontal, x, y)
            for y in (bottom, bottom+height):
                answer ^= side_sum(vertical, left, y, 0, width, stats)
                for x in range(left, left+width):
                    dense ^= evaluate(vertical, x, y)
            direct = 0
            for x, y in product(range(left, left+width), range(bottom, bottom+height)):
                direct ^= evaluate(horizontal, x+1, y) ^ evaluate(horizontal, x, y)
                direct ^= evaluate(vertical, x, y+1) ^ evaluate(vertical, x, y)
            assert answer == direct == dense
            stats["answers"] += 1
            stats["odd"] += answer
    assert stats["odd"] and stats["boundary evaluations"] < stats["all edge locations"]
    print("boundary", dict(stats))


def physical():
    for n in (34_000_000, 58_310_878):
        degree = n//8-2
        sparse_bound = (degree-2)//2
        assert 40 < 2**(n//2-2-4*degree)
        assert 2*sparse_bound+2 <= degree
        print("translate, dense exponent, sparse exponent", n, degree, sparse_bound)
    assert 8*320*10**9*365*86400 < 2**67


if __name__ == "__main__":
    affine_lines()
    sparse()
    paths()
    boundaries()
    physical()
