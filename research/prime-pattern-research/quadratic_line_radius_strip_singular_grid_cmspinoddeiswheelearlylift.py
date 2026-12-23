"""Dyadic square recursion, conic fibers and exact last-line inversion."""

from collections import Counter
from itertools import combinations, product
from math import isqrt

from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlycheck import positive_pairs, small_grids


def interval(residue, period, bound):
    first = -bound+(residue+bound) % period
    last = bound-(bound-residue) % period
    if first > last:
        return None
    centered = min(residue % period, -residue % period)
    return first, last, centered*centered


def endpoints(left, right):
    values = [a*b for a in left[:2] for b in right[:2]]
    return min(values), max(values)


def coordinates(a, b, parity):
    # a,b are the normalized variables, with raw coordinates 2a+parity,4b+1.
    return b+2*b*b+a*a+parity*a, a+2*parity*b+4*a*b


def chart(h, t, stats, omit=False):
    alpha = int(h % 8 == 7)
    beta = 1-alpha
    target = (2*h-4-2*alpha-6*beta)//8
    slot = (t-alpha-3*beta)//2
    bounds = [isqrt(2*h//weight) for weight in (2, 1, 6, 3)]
    pending = [(0, 0, 0, 0, 0)]
    answers = set()
    while pending:
        level, a, b, f, g = pending.pop()
        scale = 1 << level
        raw = (2*a+alpha, 4*b+1, 2*f+beta, 4*g+1)
        boxes = [interval(v, k*scale, limit) for v, k, limit in zip(raw, (2, 4, 2, 4), bounds)]
        stats["tests"] += 1
        if any(box is None for box in boxes):
            stats["empty"] += 1
            continue
        minimum = sum(box[2]*weight for box, weight in zip(boxes, (2, 1, 6, 3)))
        x, y = endpoints(*boxes[:2]), endpoints(*boxes[2:])
        if minimum > 2*h or not x[0]+3*y[0] <= t <= x[1]+3*y[1]:
            stats["bound"] += 1
            continue
        if all(lo == high for lo, high, _ in boxes):
            aa, bb, ff, gg = (box[0] for box in boxes)
            if bb < 0:
                aa, bb = -aa, -bb
            if gg < 0:
                ff, gg = -ff, -gg
            if bb*bb+2*aa*aa+3*gg*gg+6*ff*ff == 2*h and aa*bb+3*ff*gg == t:
                answers.add((aa, bb, ff, gg))
                stats["hits"] += 1
            else:
                stats["terminal misses"] += 1
            continue
        stats["expanded"] += 1
        p, x = coordinates(a, b, alpha)
        q, y = coordinates(f, g, beta)
        energy_bit = (target-p-3*q) // scale & 1
        slot_bit = (slot-x-3*y) // scale & 1
        if omit:
            slot_bit = (slot//scale) & 1
        for da, db in product(range(2), repeat=2):
            df = slot_bit ^ da
            dg = energy_bit ^ db ^ ((alpha ^ int(level == 0))*da) ^ ((beta ^ int(level == 0))*df)
            pending.append((level+1, a+scale*da, b+scale*db, f+scale*df, g+scale*dg))
    return answers


def conic(h, t, stats):
    n = h*h-2*t*t
    pending = [(8, (4-h) % 8, z) for z in (1, 5)]
    answers = set()
    while pending:
        m, r, z = pending.pop()
        stats["tests"] += 1
        assert (n-r*r-6*z*z) % (2*m) == 0
        x = interval(r, m, isqrt(n))
        y = interval(z, m, isqrt(n//6))
        if x is None or y is None:
            stats["empty"] += 1
            continue
        if x[2]+6*y[2] > n:
            stats["bound"] += 1
            continue
        if x[0] == x[1] and y[0] == y[1]:
            if x[2]+6*y[2] == n:
                answers.add((abs(x[0]), abs(y[0])))
                stats["hits"] += 1
            else:
                stats["terminal misses"] += 1
            continue
        stats["expanded"] += 1
        bit = (n-r*r-6*z*z)//(2*m) & 1
        for choice in (0, 1):
            pending.append((2*m, r+bit*m, z+choice*m))
    return answers


def lifted_pairs(h, t, m):
    n = h*h-2*t*t
    r = (4-h) % 8
    for z in range(1, m, 4):
        x = r
        level = 8
        while level < m:
            if (n-x*x-6*z*z)//(2*level) % 2:
                x += level
            level *= 2
        yield x, z, (n-x*x-6*z*z)//(2*m)


def product_rank(stats):
    for h, t in ((7, -3), (9, 1), (79, 13), (161, -47)):
        n = h*h-2*t*t
        for s in range(3, 10):
            m = 1 << s
            q = m//2
            pairs = list(lifted_pairs(h, t, m))
            assert len(pairs) == m//4
            assert all((n-r*r-6*z*z) % (2*m) == 0 for r, z, _ in pairs)
            width = max(i for i in range(s-2) if i*(1 << (i+2)) < q)
            lines = []
            slopes = []
            for r, z, c in pairs[:1 << width]:
                line = set()
                inv = pow(r, -1, q)
                slopes.append(6*z*inv % q)
                for y in range(q):
                    x = (c-6*z*y)*inv % q
                    assert ((r+m*x)**2+6*(z+m*y)**2-n) % (m*m) == 0
                    line.add((x, y))
                    stats["line checks"] += 1
                lines.append(line)
            for i, j in combinations(range(len(lines)), 2):
                diff = slopes[i]-slopes[j]
                assert (diff & -diff) == 8*((j-i) & (i-j))
                stats["slopes"] += 1
            counts = Counter(point for line in lines for point in line)
            assert all(any(counts[point] == 1 for point in line) for line in lines)
            stats["private columns"] += len(lines)


def dot(x, y):
    return x[0]*y[0]+x[1]*y[1]


def nearest(a, b):
    return (2*a+b)//(2*b)


def last_line(h, t, stats):
    m = 512
    q = m//2
    n = h*h-2*t*t
    found = set()
    for r, z, c in lifted_pairs(h, t, m):
        inv = pow(r, -1, q)
        a, b = (q, 0), (-6*z*inv % q, 1)
        while True:
            if dot(a, a) > dot(b, b):
                a, b = b, a
            if 2*abs(dot(a, b)) <= dot(a, a):
                break
            shift = nearest(dot(a, b), dot(a, a))
            b = (b[0]-shift*a[0], b[1]-shift*a[1])
        w = (h+m-1)//m
        assert q*q > 16*w*w*dot(a, a)
        normal = (-a[1], a[0])
        if dot(b, normal) < 0:
            normal = (a[1], -a[0])
        origin = c*inv % q
        multiple = nearest(-origin*normal[0], q)
        xx, yy = r+m*(origin+multiple*b[0]), z+m*multiple*b[1]
        dx, dy = m*a[0], m*a[1]
        quadratic = dx*dx+6*dy*dy
        linear = xx*dx+6*yy*dy
        disc = linear*linear-quadratic*(xx*xx+6*yy*yy-n)
        stats["line solves"] += 1
        if disc < 0 or isqrt(disc)**2 != disc:
            continue
        for root in {isqrt(disc), -isqrt(disc)}:
            j, remainder = divmod(root-linear, quadratic)
            if not remainder:
                item = abs(xx+j*dx), abs(yy+j*dy)
                assert item[0]**2+6*item[1]**2 == n
                found.add(item)
    return found


def cross_test(stats):
    # Check homogeneous differences between actual affine points, including coarse failures.
    for m in (8, 16, 32, 64, 128):
        q = m//2
        for h, t, step in ((7, -3, 3), (9, 1, 5), (49, 21, 7)):
            n = h*h-2*t*t
            for r, z, c in lifted_pairs(h, t, m):
                points = [(a, b, j) for a, b, j in product(range(-2, 3), range(-2, 3), range(3))
                          if (r*a+6*z*b+2*t*step*j-c) % q == 0]
                if len(points) < 3:
                    continue
                x, y, j = points[0]
                vectors = [(u-x, v-y, k-j) for u, v, k in points[1:]]
                collinear = True
                for (a, b, g), (u, v, k) in combinations(vectors, 2):
                    l, f, w = b*k-v*g, g*u-k*a, a*v-b*u
                    if not (l or f or w):
                        continue
                    collinear = False
                    assert (r*f-6*z*l) % q == (r*w-2*t*step*l) % q == 0
                    assert (6*w*w*n-(6*l*l+f*f)*(2*t*step)**2) % q == 0
                    stats["cross checks"] += 1
                stats["collinear" if collinear else "fallback"] += 1


if __name__ == "__main__":
    samples, _ = small_grids()
    for size in (192, 384, 768, 960):
        left, right, lift = Counter(), Counter(), Counter()
        offset = (192, 384, 768, 960).index(size)*48
        for h, t, expected in samples[offset:offset+48]:
            assert chart(h, t, left) == set(expected)
            if chart(h, t, Counter(), True) != set(expected):
                left["wrong carry"] += 1
            true = set(positive_pairs(h*h-2*t*t, 1, 6))
            assert conic(h, t, right) == true
            assert last_line(h, t, lift) == true
        print("Ceiling", size, "chart", dict(left), "conic", dict(right), "line", dict(lift))
    stats = Counter()
    product_rank(stats)
    cross_test(stats)
    assert stats["cross checks"] and stats["fallback"]
    print("Continuation", dict(stats))
