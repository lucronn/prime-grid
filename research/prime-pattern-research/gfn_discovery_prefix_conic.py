"""Reduced checks for conic fibers, subgroup moments and three strict powers."""

from cmath import rect
from collections import Counter, defaultdict
from itertools import product
from math import comb, gcd, isqrt, tau


TOLERANCE = 1e-10


def subgroup(p, size):
    assert (p - 1) % size == 0
    values = {pow(x, (p - 1) // size, p) for x in range(1, p)}
    assert len(values) == size
    return sorted(values)


def close(actual, expected, counts):
    error = abs(actual - expected)
    counts["max residual"] = max(counts["max residual"], error)
    assert error < TOLERANCE


def conic_fibers(p, group, counts):
    """Reconstruct the triple counts by projecting onto the first two coordinates."""
    size = len(group)
    triples = Counter(((x + y + z) % p, (x*x + y*y + z*z) % p)
                      for x, y, z in product(group, repeat=3))
    reconstructed = Counter()
    unrestricted = Counter()
    for u in range(p):
        for x, y in product(group, repeat=2):
            z = (u - x - y) % p
            v = (2 * (x*x + x*y + y*y - u * (x + y)) + u*u) % p
            unrestricted[u, v] += 1
            if z in group:
                reconstructed[u, v] += 1
    assert reconstructed == triples
    singular = {(u, v) for u, v in product(range(p), repeat=2) if (u*u - 3*v) % p == 0}
    assert singular == {((3*x) % p, (3*x*x) % p) for x in range(p)}
    mass = sum(triples[fiber] for fiber in singular)
    # On the diagonal x=y there is only one possible z. Else at most two.
    assert size <= mass <= 2 * size**2 - size
    smooth = max((n for fiber, n in triples.items() if fiber not in singular), default=0)
    counts["fibers"] += p*p
    counts["degenerate triples"] += mass
    counts["omitting z overcounts"] += sum(n > triples[f] for f, n in unrestricted.items())
    return triples, mass, smooth


def moments(p, group, roots, counts):
    size = len(group)
    triples, mass, smooth = conic_fibers(p, group, counts)
    plane = {(a, b): sum(roots[(a*x + b*x*x) % p] for x in group) / size
             for a, b in product(range(p), repeat=2)}
    pairs = Counter(((x + y) % p, (x*x + y*y) % p) for x, y in product(group, repeat=2))
    assert sum(n*n for n in pairs.values()) == 2 * size**2 - size
    fourth = p*p * (2 * size**2 - size) / size**4
    close(sum(abs(s)**4 for s in plane.values()), fourth, counts)
    # Smooth fibers exclude the origin. Keep the actual mass in Holder's inequality.
    fraction = mass / size**3
    bound = fraction + ((1 - fraction)**3 * smooth * (fourth - 1) / size**3)**0.25
    for (a, b), value in plane.items():
        mean = sum(n * plane[a*u % p, b*v % p] for (u, v), n in triples.items()) / size**3
        close(value**3, mean, counts)
        if a and b:
            assert abs(value)**3 <= bound + TOLERANCE
            counts["nontrivial smooth bounds"] += bound < 1
    counts["zero frequency breaks smooth bound"] += bound < 1 - TOLERANCE
    counts["cube identities"] += p*p

    line = Counter((x + y) % p for x, y in product(group, repeat=2))
    diagonal = line[0]
    assert diagonal == (size if p - 1 in group else 0)
    peak = max(line[t] for t in range(1, p))
    energy = sum(n*n for n in line.values())
    assert energy <= diagonal**2 + (size**2 - diagonal) * peak
    counts["omitting zero line fails"] += energy > size**2 * peak
    close(sum(abs(plane[t, 0])**4 for t in range(p)), p * energy / size**4, counts)
    for t in range(1, p):
        orbit = {(sign * x * t) % p for sign in (-1, 1) for x in group}
        amplitude = abs(plane[t, 0])
        for j in orbit:
            close(abs(plane[j, 0]), amplitude, counts)
        assert len(orbit) * amplitude**4 <= p * energy / size**4 - 1 + TOLERANCE
        counts["line orbits"] += 1


def kernel_checks(p, group, roots, counts):
    """Average within each x fiber first. Retain the exact ratio sum for comparison."""
    size = len(group)
    for start in range(1, size + 1):
        for e, f in ((start, 4 * start + 1), (2 * start + 1, start)):
            fibers = defaultdict(list)
            for w in group:
                fibers[pow(w, e, p)].append(pow(w, f, p))
            kernel = fibers[1]
            d = gcd(e, size)
            assert len(kernel) == d and len(fibers) * d == size
            image = {z for zs in fibers.values() for z in zs}
            assert len(image) == size // gcd(f, size)
            assert all(set(zs) == {zs[0] * t % p for t in kernel} for zs in fibers.values())
            linear = [sum(roots[c*z % p] for z in image) / len(image) for c in range(p)]
            bias = max(map(abs, linear[1:]))
            bound = 1 / d + (1 - 1 / d) * bias
            phases = [tuple(roots[(a*x + b*x*x) % p] for x in fibers)
                      for a, b in product(range(p), repeat=2)]
            for c in range(1, p):
                conditional = [sum(roots[c*z % p] for z in zs) / d for zs in fibers.values()]
                second = sum(abs(v)**2 for v in conditional) / len(fibers)
                ratio_sum = sum(linear[c * (1 - t) % p] for t in kernel) / d
                close(second, ratio_sum, counts)
                assert second <= bound + TOLERANCE
                peak = max(abs(sum(x*z for x, z in zip(row, conditional, strict=True)))
                           for row in phases) / len(fibers)
                assert peak**2 <= second + TOLERANCE
                counts["kernel second moments"] += 1
                counts["nontrivial kernel frequencies"] += len(phases) if bound < 1 else 0
                if d > 1:
                    counts["dropping diagonal fails"] += peak**2 > bound - 1/d + TOLERANCE
            # At c=0 and e divisible by the group order, x=1 even at a=1,b=0.
            if d == size > 1:
                assert abs(phases[p][0])**2 > bound + TOLERANCE
                counts["zero z frequency fails"] += 1
            counts["kernel frequencies"] += (p - 1) * p*p
            counts["power panels"] += 1


def rank_and_kernel(rows, p):
    """Exact field elimination. Return a nonzero null vector when one exists."""
    matrix = [[entry % p for entry in row] for row in rows]
    width = len(matrix[0])
    pivots = []
    for j in range(width):
        i = len(pivots)
        source = next((k for k in range(i, len(matrix)) if matrix[k][j]), None)
        if source is None:
            continue
        matrix[i], matrix[source] = matrix[source], matrix[i]
        inverse = pow(matrix[i][j], -1, p)
        matrix[i] = [value * inverse % p for value in matrix[i]]
        for k, row in enumerate(matrix):
            if k != i and row[j]:
                matrix[k] = [(a - row[j]*b) % p for a, b in zip(row, matrix[i], strict=True)]
        pivots.append(j)
    if len(pivots) == width:
        return width, None
    free = next(j for j in range(width) if j not in pivots)
    solution = [0] * width
    solution[free] = 1
    for i, j in enumerate(pivots):
        solution[j] = -matrix[i][free] % p
    assert all(sum(x*y for x, y in zip(row, solution, strict=True)) % p == 0 for row in rows)
    return len(pivots), solution


SIZE = 256
# B = floor(L^(1/8)) = 2, A = 4. Each entry stores a and the two actual powers.
BASIS = [(a, a + b*SIZE, c*SIZE) for a, b, c in product(range(4), range(2), range(2))]


def evaluation_rank(points, p):
    rows = [[pow(x, q, p) * pow(y, r, p) for _, q, r in BASIS] for x, y in points]
    return rank_and_kernel(rows, p)[0]


def curve_check(group, p, conic=None):
    """Use a rational point for the conic parametrization and check every torus hit."""
    if conic is None:
        def equation(x, y):
            return x + y - 1

        def gradient(x, y):
            return 1, 1

        points = [(x, (1 - x) % p) for x in range(2, 98)]
    else:
        u, v, x0, y0 = conic

        def equation(x, y):
            return x*x + y*y + (u - x - y)**2 - v

        def gradient(x, y):
            return 2 * (2*x + y - u), 2 * (x + 2*y - u)

        assert equation(x0, y0) % p == 0 and (u*u - 3*v) % p != 0
        fx, fy = gradient(x0, y0)
        points = []
        for slope in range(1, 97):
            divisor = 2 * (1 + slope + slope*slope) % p
            if divisor:
                step = -(fx + slope*fy) * pow(divisor, -1, p) % p
                points.append(((x0 + step) % p, (y0 + slope*step) % p))
    assert len(set(points)) >= 90 and all(equation(x, y) % p == 0 for x, y in points)
    assert evaluation_rank(points, p) == len(BASIS)

    # After applying D, replace x^L and y^L by 1. On the line use D twice.
    constraints = []
    for x, y in points:
        fx, fy = gradient(x, y)
        constraints.append([x**a for a, q, r in BASIS])
        constraints.append([x**a * (q*y*fy - r*x*fx) for a, q, r in BASIS])
        if conic is None:
            constraints.append([x**a * ((q*y - r*x)**2 - (q + r)*x*y) for a, q, r in BASIS])
    rank, coefficients = rank_and_kernel(constraints, p)
    assert coefficients is not None
    hits = [(x, y) for x, y in product(group, repeat=2) if equation(x, y) % p == 0]
    assert hits
    for x, y in hits:
        fx, fy = gradient(x, y)
        assert fx % p or fy % p
        # Independently expand the original polynomial in a tangent direction.
        for degree in range(3 if conic is None else 2):
            value = 0
            for coefficient, (_, q, r) in zip(coefficients, BASIS, strict=True):
                for i in range(degree + 1):
                    j = degree - i
                    if i <= q and j <= r:
                        term = comb(q, i) * pow(x, q - i, p) * fy**i
                        term *= comb(r, j) * pow(y, r - j, p) * (-fx)**j
                        value += coefficient * term
            assert value % p == 0
    print("Curve, basis rank, derivative constraint rank, hits", conic, len(BASIS), rank, len(hits))
    return rank, len(hits)


def stepanov():
    p = 7681
    assert all(p % i for i in range(2, isqrt(p) + 1))
    group = subgroup(p, SIZE)
    curves = (None, (1, 1, 0, 0), (0, 2, 1, 0), (2, 2, 0, 1))
    results = [curve_check(group, p, curve) for curve in curves]
    assert results == [(13, 12), (12, 10), (12, 6), (12, 13)]

    omega = next(x for x in range(2, p) if (x*x + x + 1) % p == 0)
    for ratio in (-1, omega):
        # The zero line and a component of u=v=0 force y^L proportional to x^L.
        rank = evaluation_rank([(x, ratio*x % p) for x in range(1, 97)], p)
        assert rank == 12
    # At p=L+1 the line has a polynomial dependence via Frobenius.
    # x^257 + (1-x)y^256 - 1 vanishes for y=1-x.
    assert all(comb(257, i) % 257 == 0 for i in range(1, 257))
    assert {(257, 0), (0, 256), (1, 256), (0, 0)} <= {(q, r) for _, q, r in BASIS}
    bad_rank = evaluation_rank([(x, 1-x) for x in range(2, 98)], 257)
    assert bad_rank == 4
    print("Zero line, degenerate component and small-characteristic ranks", 12, 12, bad_rank)


def main():
    counts = Counter()
    for p in (5, 7, 11, 13, 17, 19):
        roots = [rect(1, tau * j / p) for j in range(p)]
        for size in range(1, p):
            if (p - 1) % size == 0:
                group = subgroup(p, size)
                moments(p, group, roots, counts)
                kernel_checks(p, group, roots, counts)
                counts["subgroups"] += 1
    assert counts["subgroups"] == 28
    assert counts["fibers"] == counts["cube identities"] == 5380
    assert counts["power panels"] == 270 and counts["kernel frequencies"] == 959_116
    assert all(value > 0 for name, value in counts.items() if name != "max residual")
    print(dict(counts))
    stepanov()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    main()
