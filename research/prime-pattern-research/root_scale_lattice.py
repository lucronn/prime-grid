"""Fraction-free lattice reduction and exact bounded enumeration for radix carries."""

from math import isqrt, prod


def exact(numerator, denominator):
    quotient, remainder = divmod(numerator, denominator)
    assert not remainder
    return quotient


def gram_data(rows):
    """Leading Gram determinants D and projection numerators mu[i,j]*D[j+1]."""
    n = len(rows)
    matrix = [[sum(x*y for x, y in zip(a, b)) for b in rows] for a in rows]
    det = [1]
    for k in range(n):
        pivot = matrix[k][k]
        assert pivot > 0
        for i in range(k+1, n):
            for j in range(k+1, i+1):
                matrix[i][j] = exact(pivot*matrix[i][j]-matrix[i][k]*matrix[j][k], det[k])
        det.append(pivot)
    return det, [row[:i] for i, row in enumerate(matrix)]


def reduce_basis(rows, counts, delta=75):
    """Integer LLL with Lovasz parameter delta/100. All row operations are unimodular."""
    assert 25 < delta < 100
    n = len(rows)
    basis = [list(row) for row in rows]
    det, coeff = gram_data(basis)
    k = 1
    while k < n:
        for j in reversed(range(k)):
            divisor = det[j+1]
            dot = coeff[k][j]
            if 2*abs(dot) <= divisor:
                continue
            q = (dot+divisor//2)//divisor
            basis[k] = [x-q*y for x, y in zip(basis[k], basis[j])]
            coeff[k][j] -= q*divisor
            for t in range(j):
                coeff[k][t] -= q*coeff[j][t]
            counts["reductions"] += 1
        left, mid, right = det[k-1:k+2]
        cross = coeff[k][k-1]
        if 100*(left*right+cross*cross) >= delta*mid*mid:
            k += 1
            continue
        basis[k], basis[k-1] = basis[k-1], basis[k]
        coeff[k-1], coeff[k] = coeff[k][:-1], coeff[k-1]+[cross]
        det[k] = exact(left*right+cross*cross, mid)
        for i in range(k+1, n):
            x, y = coeff[i][k-1:k+1]
            coeff[i][k-1] = exact(cross*x+left*y, mid)
            coeff[i][k] = exact(right*x-cross*y, mid)
        counts["swaps"] += 1
        k = max(1, k-1)
    assert gram_data(basis) == (det, coeff)
    return basis, det, coeff


class NodeLimit(Exception):
    """The caller must report this search as unresolved."""


def box(rows, bounds, counts, limit=20_000):
    """Return all lattice points in a symmetric box. Discard partial output on a cap."""
    n = len(rows)
    assert len(bounds) == n and all(len(row) == n for row in rows) and min(bounds) > 0
    width = max(bounds).bit_length()
    weights = [1 << (width-bound.bit_length()) for bound in bounds]
    scaled = [[v*w for v, w in zip(row, weights)] for row in rows]
    basis, det, coeff = reduce_basis(scaled, counts)
    unscaled = [[exact(v, w) for v, w in zip(row, weights)] for row in basis]
    radius = sum((v*w)**2 for v, w in zip(bounds, weights))
    coordinates = [0]*n
    points = []
    stop = counts["nodes"]+limit

    def visit(i, slack):
        # slack = remaining squared radius times the current leading Gram determinant.
        offset = sum(coeff[j][i]*coordinates[j] for j in range(i+1, n))
        reach = isqrt(slack*det[i])
        lower = -((reach+offset)//det[i+1])
        upper = (reach-offset)//det[i+1]
        if i == 0:
            # Intersect the last line with the box, not just the surrounding sphere.
            tail = [sum(coordinates[j]*unscaled[j][r] for j in range(1, n)) for r in range(n)]
            for value, step, bound in zip(tail, unscaled[0], bounds):
                if not step:
                    if abs(value) > bound:
                        return
                    continue
                if step < 0:
                    value, step = -value, -step
                lower = max(lower, -((bound+value)//step))
                upper = min(upper, (bound-value)//step)
        for v in range(lower, upper+1):
            if counts["nodes"] >= stop:
                raise NodeLimit
            counts["nodes"] += 1
            coordinates[i] = v
            if i:
                used = v*det[i+1]+offset
                visit(i-1, exact(slack*det[i]-used*used, det[i+1]))
            else:
                point = tuple(x+v*y for x, y in zip(tail, unscaled[0]))
                assert all(abs(x) <= b for x, b in zip(point, bounds))
                counts["box points"] += 1
                points.append(point)

    try:
        visit(n-1, radius*det[n])
    except NodeLimit:
        counts["capped"] += 1
        return None
    return points


def graph(slopes, p):
    """Basis of (x, c_1 x+p z_1, ..., c_d x+p z_d)."""
    rows = [[1]+[v % p for v in slopes]]
    for j in range(len(slopes)):
        row = [0]*(len(slopes)+1)
        row[j+1] = p
        rows.append(row)
    return rows


def lower_count(size, bounds, p):
    """Pigeonhole differences of x=0,...,size give distinct positive hits."""
    buckets = prod((p+b)//(b+1) for b in bounds)
    return size//buckets


def dual_box(slopes, p, bounds, counts, limit=20_000):
    """Enumerate w_i = slopes_i*w_0 mod p with a small-determinant dual basis."""
    assert slopes[0] == 1 and len(slopes) == len(bounds)
    length = len(slopes)
    rows = [[p]+[0]*(length-1)]
    for i in range(1, length):
        row = [-slopes[i]]+[0]*(length-1)
        row[i] = 1
        rows.append(row)
    basis, det, coeff = reduce_basis(rows, counts, delta=97)
    assert det[-1] == p*p
    assert all(sum(a*b for a, b in zip(row, slopes)) % p == 0 for row in basis)
    caps = [sum(abs(x)*b for x, b in zip(row, bounds))//p for row in basis]
    if not any(caps):
        counts["immediate"] += 1
        return [(0,)*length]

    # f_i = D_i b_i^* is integral. Project off one earlier row at a time.
    orthogonal = []
    for i, row in enumerate(basis):
        f = row
        for j in range(i):
            f = [exact(det[j+1]*x-coeff[i][j]*y, det[j]) for x, y in zip(f, orthogonal[j])]
        assert sum(x*x for x in f) == det[i]*det[i+1]
        orthogonal.append(f)
    points = []
    stop = counts["dual nodes"]+limit

    def visit(i, projection, slack):
        # projection, slack are scaled by D_i. Each dual dot product is p times an integer.
        if i == length:
            point = tuple(exact(x, det[i]) for x in projection)
            if all(abs(x) <= b for x, b in zip(point, bounds)):
                assert all((x-s*point[0]) % p == 0 for x, s in zip(point, slopes))
                points.append(point)
            return
        offset = sum(x*y for x, y in zip(projection, basis[i]))
        reach = isqrt(slack*det[i+1])
        step = p*det[i]
        cap = caps[i]
        lower = max(-cap, -((reach-offset)//step))
        upper = min(cap, (reach+offset)//step)
        for q in range(lower, upper+1):
            if counts["dual nodes"] >= stop:
                raise NodeLimit
            counts["dual nodes"] += 1
            residual = q*step-offset
            next_projection = [exact(det[i+1]*x+residual*y, det[i])
                               for x, y in zip(projection, orthogonal[i])]
            next_slack = exact(slack*det[i+1]-residual**2, det[i])
            visit(i+1, next_projection, next_slack)

    try:
        visit(0, [0]*length, sum(b*b for b in bounds))
    except NodeLimit:
        counts["dual capped"] += 1
        return None
    return points
