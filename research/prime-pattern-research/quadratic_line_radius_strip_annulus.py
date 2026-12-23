"""Count consecutive Gaussian addresses by one affine line per angular sector."""

from collections import Counter
from math import isqrt
from time import process_time

from quadratic_line_radius_rotation import reference
from quadratic_line_radius_strip_stream import half_sweep


def determinant(v, w):
    return v[0]*w[1]-v[1]*w[0]


def dot(v, w):
    return v[0]*w[0]+v[1]*w[1]


def advance(base, step, k):
    return base[0]+k*step[0], base[1]+k*step[1]


def ceil_div(x, m):
    return -((-x)//m)


def norm_label(X, address):
    return (X-1)**2-X*(1+8*address)


def cosets(X, W):
    # Signed orientation, with both coordinates allowed to run over Z.
    inverse = [0]*W
    for t in range(W):
        inverse[(t+2*t*t) % W] = t
    for d in range(W):
        constant = 5+25*d+32*d*d-5*X//128
        t = inverse[-constant % W]
        carry = (constant+t+2*t*t)//W
        x, z = 25+64*d, 1+4*t
        inv = pow(z, -1, 2*W)
        intercept = -carry*inv % (2*W)
        step = -x*inv % (2*W)
        origin = (x, 4*z+16*W*intercept)
        assert (dot(origin, origin)-1-5*X) % (8*X) == 0
        yield origin, (64*W, 16*W*step), (0, 32*W*W)


def turn(point):
    return point[1], -point[0]


def project(point, n, i):
    x, y = point
    return n*x+i*y, n*y-i*x


def reduce_plane(first, second, n, i, width, height, counts):
    # Retain the physical vectors, minimizing length in the scaled sector.
    def scaled(v):
        u, w = project(v, n, i)
        return u*height, w*width

    f, g = scaled(first), scaled(second)
    while True:
        if dot(g, g) < dot(f, f):
            first, second, f, g = second, first, g, f
        length = dot(f, f)
        coefficient = dot(f, g)
        if 2*abs(coefficient) <= length:
            break
        shift = (2*coefficient+length)//(2*length)
        g = advance(g, f, -shift)
        second = advance(second, first, -shift)
        counts["reductions"] += 1
    if determinant(first, second) < 0:
        second = (-second[0], -second[1])
    return first, second


def disk_on_ray(origin, step, n, i, radius_squared, min_projection=0, span=1):
    weight = dot(step, step)
    offset = dot(origin, step)
    discriminant = weight*radius_squared-determinant(step, origin)**2
    if discriminant < 0:
        return 0
    root = isqrt(discriminant)
    lower = ceil_div(-root-offset, weight)
    upper = (root-offset)//weight
    v0 = n*origin[1]-i*origin[0]
    dv = n*step[1]-i*step[0]
    bounds = [(v0, dv), (span*origin[0]-v0-1, span*step[0]-dv)]
    if min_projection:
        bounds.append((n*origin[0]+i*origin[1]-min_projection, n*step[0]+i*step[1]))
    for intercept, slope in bounds:
        if slope > 0:
            lower = max(lower, ceil_div(-intercept, slope))
        elif slope < 0:
            upper = min(upper, intercept//(-slope))
        elif intercept < 0:
            return 0
    return max(0, upper-lower+1)


def line_in_sector(lattice, n, i, minimum, maximum, counts):
    D = n*n+i*i
    height = isqrt(maximum)
    low_squared = max(0, D*minimum-maximum)
    left = isqrt(low_squared)
    left += left*left < low_squared
    right = isqrt(D*maximum)
    if left > right:
        return None
    width = max(1, right-left)
    base, a, b = lattice
    first, second = reduce_plane(a, b, n, i, width, height, counts)
    u, v = project(first, n, i)
    # The determinant with the short vector indexes parallel lattice lines.
    delta = D*determinant(first, second)
    assert 8*width*height <= 3*delta
    offset = D*determinant(first, base)
    start = min(-v*left, -v*right)+min(0, u*height)
    end = max(-v*left, -v*right)+max(0, u*height)
    assert end-start < delta
    k = ceil_div(start-offset, delta)
    if offset+delta*k > end:
        return None
    return advance(base, second, k), first


def row_counts(X, row, intervals):
    W = isqrt(X//32)
    R = 2*W
    assert R*R == X//8 and 0 <= row < R
    n = 1 << ((W.bit_length()+2)//3)
    assert n**3 >= 2*W and (n//2)**3 < 2*W
    assert all(0 <= start < end <= R for start, end in intervals)
    labels = [(norm_label(X, R*row+end-1), norm_label(X, R*row+start))
              for start, end in intervals]
    minimum, maximum = min(x for x, _ in labels), max(y for _, y in labels)
    counts = Counter()
    totals = [0]*len(labels)
    singletons = [0]*len(labels)
    outer = [0]*len(labels)
    for lattice in cosets(X, W):
        for _ in range(4):
            for i in range(-n, n):
                counts["sectors"] += 1
                line = line_in_sector(lattice, n, i, minimum, maximum, counts)
                if line is None:
                    continue
                counts["lines"] += 1
                for j, (lo, hi) in enumerate(labels):
                    through = disk_on_ray(*line, n, i, hi)
                    amount = through-disk_on_ray(*line, n, i, lo-1)
                    assert amount >= 0
                    totals[j] += amount
                    singletons[j] += int(amount > 0)
                    outer[j] += through
                    counts["multiple"] += amount >= 2
            lattice = tuple(map(turn, lattice))
    assert counts["sectors"] == 8*n*W
    counts["endpoints"] = 2*len(labels)*counts["lines"]
    counts["wrong outer only"] = sum((x-y) % 2 for x, y in zip(totals, outer))
    counts["wrong one point"] = sum((x-y) % 2 for x, y in zip(totals, singletons))
    return totals, counts


def controls(a, grand):
    X = 2**a
    R = isqrt(X//8)
    if a <= 9:
        rows = list(range(R))
        queries = [(i, j) for i in range(R) for j in range(i+1, R+1)]
    else:
        rows = [0, R//2, R-1] if a <= 17 else [R//2]
        queries = [(0, R), (0, 1), (R-1, R), (R//4, 3*R//4)]
    start = process_time()
    table = [0]*(X//8)
    for pair in half_sweep(X):
        for h in pair:
            if h < len(table):
                table[len(table)-1-h] += 1
    sweep = process_time()-start
    if a <= 17:
        independent = reference(X, 16)
        assert all(t % 2 == b for t, b in zip(table, reversed(independent)))
    start = process_time()
    stats = Counter()
    for row in rows:
        result, measured = row_counts(X, row, queries)
        stats.update(measured)
        assert result == [sum(table[row*R+i:row*R+j]) for i, j in queries]
        stats["queries"] += len(queries)
        stats["points"] += result[queries.index((0, R))]
    elapsed = process_time()-start
    grand.update(stats)
    print("Height, rows, queries, sectors, lines, points, sweep/sector CPU ms", a,
          len(rows), len(queries)*len(rows), stats["sectors"], stats["lines"],
          stats["points"], round(sweep*1000, 3), round(elapsed*1000, 3))


if __name__ == "__main__":
    totals = Counter()
    for exponent in range(7, 24, 2):
        controls(exponent, totals)
    assert totals["wrong one point"] and totals["wrong outer only"]
    print("Row totals", dict(totals))
