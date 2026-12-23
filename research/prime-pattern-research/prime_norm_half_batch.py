"""Simultaneous signed norm sums with an affine slot coordinate."""

from collections import Counter, defaultdict
from itertools import product
from math import isqrt

from flint import fmpz_mat

from prime_norm_half_jump import address, first, second


def dot(a, b):
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]


def cross(a, b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])


def add(a, m, b):
    return tuple(x+m*y for x, y in zip(a, b))


def reduced_basis(slopes, modulus, scales):
    x, y, z = scales
    line, slot = slopes
    matrix = fmpz_mat([[x, y*line, 0], [0, y*modulus, 0], [0, y*slot, z]])
    return reduce_matrix(matrix, modulus, scales)


def reduce_matrix(matrix, modulus, scales):
    """Reduce an arbitrary full kernel basis in the scaled coordinates."""
    x, y, z = scales
    a, b, c = [tuple(map(int, row)) for row in matrix.lll().tolist()]
    # The third projection depends only on the span of the first two rows.
    normal = cross(a, b)
    area = dot(normal, normal)
    det = dot(normal, c)
    assert abs(det) == x*y*z*modulus
    assert dot(a, a)**2 <= 2*area
    assert area**2 <= 2*det**2*dot(a, a)
    while True:
        if dot(b, b) < dot(a, a):
            a, b = b, a
        norm = dot(a, a)
        if 2*abs(dot(a, b)) <= norm:
            break
        quotient = (2*dot(a, b)+norm)//(2*norm)
        b = add(b, -quotient, a)
    assert 3*dot(b, b)*dot(a, a) <= 4*area
    return a, b, c, cross(normal, a), normal


def projection(direction, step, origin, box):
    """The integer interval in one projection, including both endpoints."""
    low = high = -dot(direction, origin)
    for weight, (left, right) in zip(direction, box):
        low += min(weight*left, weight*right)
        high += max(weight*left, weight*right)
    gap = dot(direction, step)
    if gap < 0:
        low, high, gap = -high, -low, -gap
    return range(-(-low//gap), high//gap+1)


def clip(origin, step, box):
    left, right = [], []
    for x, dx, (lo, hi) in zip(origin, step, box):
        if dx == 0:
            if not lo <= x <= hi:
                return range(0)
            continue
        if dx < 0:
            x, dx, lo, hi = -x, -dx, -hi, -lo
        left.append(-((x-lo)//dx))
        right.append((hi-x)//dx)
    return range(max(left), min(right)+1)


def roots(a, b, c):
    if not a:
        assert b
        if c % b == 0:
            yield -c//b
        return
    disc = b*b-4*a*c
    if disc < 0:
        return
    d = isqrt(disc)
    if d*d == disc:
        for v in {-b-d, -b+d}:
            if v % (2*a) == 0:
                yield v//(2*a)


def read_row(data, basis, scales, bottom, widths, stats):
    size, x, y, start, stride, intercept = data
    a, b, c, second_normal, normal = basis
    box = [(s*lo, s*(lo+width-1)) for s, lo, width in zip(scales, bottom, widths)]
    origin = (0, scales[1]*intercept, 0)
    planes = projection(normal, c, origin, box)
    stats["row projections"] += 1
    assert len(planes) <= 1
    if not planes:
        stats["plane misses"] += 1
        return set(), set()
    base = add(origin, planes[0], c)
    lines = projection(second_normal, b, base, box)
    stats["line clips"] += len(lines)
    stats["second misses"] += not lines
    if len(lines) > 1:
        stats["multiple lines"] += 1
        v = a if a[:2] != (0, 0) else b
        assert v[:2] != (0, 0)
        scale = max(scales[i]*widths[i] for i in range(3))
        assert (len(lines)-1)**2 * dot(v, v) < 4*scale**2
    raw, hits = set(), set()
    dr, dy, di = (d//s for d, s in zip(a, scales))
    dr *= size
    dy *= size
    for j in lines:
        origin = add(base, j, b)
        valid = clip(origin, a, box)
        if not valid:
            continue
        u, v, i = (d//s for d, s in zip(origin, scales))
        r, y0 = x+size*u, y+size*v
        aa = 2*dr*dr+24*dy*dy
        bb = (4*r+1)*dr+(48*y0+9)*dy-stride*di
        cc = first(r)+second(y0)-start-stride*i
        stats["root calls"] += 1
        stats["pure slots"] += not aa
        for t in roots(aa, bb, cc):
            if t in valid:
                point = r+t*dr, y0+t*dy, i+t*di
                assert first(point[0])+second(point[1]) == start+point[2]*stride
                hits.add(point)
                stats["interior hits"] += valid[0] < t < valid[-1]
        # Only the regression check materializes the members of a line.
        for t in valid:
            record = r+t*dr, y0+t*dy, i+t*di
            assert record not in raw
            raw.add(record)
    return raw, hits


def direct_table(size, u, v, residue):
    """Use real signed points, grouped by the complete norm residue."""
    table = defaultdict(set)
    ys = defaultdict(list)
    for y in range(-size*v//2, size*v//2):
        ys[second(y) % size].append(y)
    for r in range(-size*u//2, size*u//2):
        for y in ys[(residue-first(r)) % size]:
            value = first(r)+second(y)
            table[r % size, value % (4*size**2)].add((r, y))
    return table


def positive_count(label):
    count = 0
    for x in range(1, isqrt(label//4)+1):
        square, remainder = divmod(label-4*x*x, 3)
        count += remainder == 0 and square > 0 and isqrt(square)**2 == square
    return count


def forced_lines(stats):
    # A stride invisible to the secant permits the slot direction and an
    # entire short spatial direction in the same plane.
    p, u, v, n = 9, 8, 4, 4
    size = 2**p
    stride = 4*size**2
    for x in range(size):
        y = address(-1, x, p)
        if (4*x+1+2*size-48*y-9) % (4*size) == 0:
            break
    else:
        raise AssertionError("missing slope")
    r, s = x-size, y+size
    start = first(r)+second(s)-stride
    assert start > 0 and (start-first(x)-second(y)) % stride == 0
    scales = (1, 2, 2)
    basis = reduced_basis((-1, 0), 4*size, scales)
    data = size, x, y, start, stride, 0
    raw, hits = read_row(data, basis, scales, (-4, -2, 0), (u, v, n), stats)
    direct = {(x+size*a, y+size*b, i) for a, b, i in
              product(range(-4, 4), range(-2, 2), range(n)) if a+b == 0}
    assert raw == direct
    assert hits == {(a, b, i) for a, b, i in raw if first(a)+second(b) == start+stride*i}
    assert (r, s, 1) in hits
    # Below the determinant threshold several planes really can occur.
    small = reduced_basis((3, 0), 8, (1, 2, 1))
    box = [(-4, 3), (-4, 2), (0, 7)]
    planes = projection(small[4], small[2], (0, 0, 0), box)
    assert len(planes) > 1
    stats["underresolved planes"] += len(planes)


def replay():
    stats = Counter()
    for p, u, n in [(4, 2, 2), (5, 2, 4), (6, 4, 2), (7, 4, 4), (8, 8, 2)]:
        size = 2**p
        v = u//2
        scale = max(u, n)
        scales = (scale//u, scale//v, scale//n)
        assert 4*size >= 16*u*v*n
        lower = (-u//2, -v//2)
        table = direct_table(size, u, v, -1)
        limit = min(first(size*u//2), second(size*v//2))-1
        for multiplier in [2, 4, 6, size, 4*size, 12*size]:
            stride = size*multiplier
            # All anchors agree at the base cut. Reuse a reduction across rows.
            starts = (3*size-1, 3*size-1, 7*size-1)
            widths = n, n//2, n//2
            exact = Counter()
            for x in range(size):
                y = address(starts[0], x, p)
                inverse = pow(48*y+9, -1, 4*size)
                slopes = (-(4*x+1+2*size)*inverse % (4*size),
                          multiplier*inverse % (4*size))
                basis = reduced_basis(slopes, 4*size, scales)
                stats["reductions"] += 1
                bottom = (lower[0], (-size*v//2-y+size-1)//size, 0)
                assert bottom[1] in (lower[1], lower[1]+1)
                for row, (start, length) in enumerate(zip(starts, widths)):
                    carry = (start-first(x)-second(y))//size
                    intercept = carry*inverse % (4*size)
                    data = size, x, y, start, stride, intercept
                    raw, hits = read_row(data, basis, scales, bottom, (u, v, length), stats)
                    truth = {(r, s, i) for i in range(length)
                             for r, s in table[x, (start+stride*i) % (4*size**2)]}
                    assert raw == truth
                    assert hits == {(r, s, i) for r, s, i in truth
                                    if first(r)+second(s) == start+stride*i}
                    stats["affine"] += len(raw)
                    stats["hits"] += len(hits)
                    stats["tangent losses"] += sum((r-x)//size % 2 for r, s, i in hits)
                    exact.update((row, i) for r, s, i in hits)
            for row, (start, length) in enumerate(zip(starts, widths)):
                for i in range(length):
                    target = start+i*stride
                    if target <= limit and target % 3 == 0:
                        assert positive_count(32*target+31) == exact[row, i]
                        stats["positive checks"] += 1
    forced_lines(stats)
    print("joint scan", dict(stats))
    assert stats["multiple lines"] and stats["interior hits"] and stats["tangent losses"]


def means():
    stats = Counter()
    for p in range(2, 8):
        size = 2**p
        u, v, n = 4, 2, 4
        table = direct_table(size, u, v, -1)
        for w in range(1, p+2):
            gap = size*2**w
            period = 4*size**2//gap
            base = gap//2-1
            for stride in (gap, 6*gap, 4*size**2):
                total = 0
                for a in range(period):
                    start = base+3*gap*a
                    total += sum(len(table.get((x, (start+i*stride) % (4*size**2)), ()))
                                 for x in range(size) for i in range(n))
                    stats["anchors"] += 1
                fixed = sum(len(pairs) for (_, residue), pairs in table.items()
                            if (residue-base) % gap == 0)
                assert total == n*fixed
                if gap <= u*size:
                    assert total*4 == period*n*u*v
                    stats["balanced"] += 1
                else:
                    stats["incomplete errors"] += total*4 != period*n*u*v
                stats["panels"] += 1
                stats["survivors"] += total
    assert stats["incomplete errors"]
    print("complete means", dict(stats))


def order(value):
    return (value & -value).bit_length()-1 if value else 1000


def displacement_test():
    stats = Counter()
    for p, w in [(4, 2), (5, 2), (6, 3), (7, 2), (8, 3)]:
        size = 2**p
        delta = 3*2**w
        # Tally every possible x at each displacement by a separate histogram.
        y_for = {second(y) % size: y for y in range(size)}
        ys = [y_for[(-1-first(x)) % size] for x in range(size)]
        for a, b in product(range(-15, 16), range(-7, 8)):
            if a == b == 0:
                continue
            j = min(order(a), order(b))
            aa, bb = a >> j, b >> j
            starts = Counter(((4*x+1+2*size)*a+(48*y+9)*b) % (4*size)
                             for x, y in enumerate(ys))
            for c in range(-7, 8):
                count = starts[delta*c % (4*size)]
                if not count:
                    continue
                stats["occupied"] += 1
                if j < w:
                    assert order(a) == order(b) and count <= 2**j
                    if j+2 <= w:
                        assert (aa+bb) % 4 == 0
                    stats["low"] += 1
                    continue
                r = size >> j
                z = (delta*c) >> j
                f = aa*aa+12*bb*bb
                assert order(f) <= 4
                disc = f+4*z*z
                num = sum((3*q*q+disc) % r == 0 for q in range(r))
                assert count <= 64*2**j*num
                assert num**2 <= 16*min(r, 2**order(disc))
                stats["high"] += 1
                stats["ordinary bound exceeded"] += count > 2**j
    for h in range(1, 11):
        modulus = 2**h
        for b, z in product(range(1, 16, 2), range(16)):
            hits = sum((a*a+12*b*b+4*z*z) % modulus == 0 for a in range(modulus))
            assert hits <= 16
            stats["square tests"] += 1
    print("displacements", dict(stats))


def parameters():
    k, p, n = 166096420, 110730954, 22
    u, v = k-2-p, k-3-p
    w = 117521795-p
    assert p+2-u-v-n == 7 and 3*p == 2*k+n
    assert 2*p+2-117521795 <= k+400
    assert w > 2 and w < v and p/2-u == 13
    assert 25+13-w//2 < -3000000
    assert w-1 > 3000000
    # With 2^n slots the missing c endpoint pays for the high part.
    assert n+4 < 3000000
    assert p-67 > 110730886
    print("log2 T, U, V, normalized determinant, minimum w", p, u, v, p+2-u-v-n, w)


if __name__ == "__main__":
    parameters()
    replay()
    means()
    displacement_test()
