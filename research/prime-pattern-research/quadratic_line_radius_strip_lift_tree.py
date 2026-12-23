"""Full-start pruning of partial Gaussian lifts and constructive occupancy."""

from collections import Counter
from math import gcd, isqrt, prod

from quadratic_line_radius_strip_annulus import advance, ceil_div, determinant, dot
from quadratic_line_radius_strip_octant import lattices, population
from quadratic_line_radius_strip_square_line import low_pairs


def children(seed, U, p, target):
    x, y = seed
    if U % p:
        inverse = pow(U, -1, p)
        for r, z in low_pairs(p, target):
            yield x+U*((r-x)*inverse % p), y+U*((2*z-y)*inverse % p)
        return
    residual = (target-x*x-y*y)//U*pow(2, -1, p) % p
    if y % p:
        inverse = pow(y, -1, p)
        for i in range(p):
            yield x+U*i, y+U*((residual-x*i)*inverse % p)
    else:
        inverse = pow(x, -1, p)
        for i in range(p):
            yield x+U*((residual-y*i)*inverse % p), y+U*i


def rows(seed, U, n, i, lo, hi, leaf, stats):
    """Count a complete leaf, or stop the prefix test at the first point."""
    x0, y0 = seed
    g = gcd(x0, U)
    h = U//g
    residual = (lo-x0*x0-y0*y0)//U*pow(2, -1, U) % U
    v0 = residual*pow(y0, -1, g) % g
    inverse = pow(x0//g, -1, h)
    dx = U*h
    total = 0
    low_y = max(1, isqrt(lo*i*i//(n*n+i*i)))
    high_y = isqrt(hi*(i+1)**2//(n*n+(i+1)**2))
    first_y = low_y+(y0+U*v0-low_y) % (U*g)
    for y in range(first_y, high_y+1, U*g):
        stats["rows"] += 1
        left = max(n*y//(i+1)+1, isqrt(lo-1-y*y)+1)
        right = isqrt(hi-y*y)
        if i:
            right = min(right, n*y//i)
        if left > right:
            continue
        v = (y-y0)//U
        xres = x0+U*((residual-y0*v)//g*inverse % h)
        first = left+(xres-left) % dx
        for x in range(first, min(right+1, first+4*dx), dx):
            if (x*x+y*y) % 8 == 5:
                if not leaf:
                    return 1
                total += 1+(right-x)//(4*dx)
    return total


def tree(order, n, lo, hi, stats):
    def visit(seed, U, i, level):
        assert (dot(seed, seed)-lo) % U == 0
        leaf = level == len(order)
        stats["nodes"] += 1
        hits = rows(seed, U, n, i, lo, hi, leaf, stats)
        if leaf:
            stats["leaves"] += 1
            return hits
        if not hits:
            stats["cuts"] += 1
            return 0
        p = order[level]
        return sum(visit(next_seed, U*p, i, level+1)
                   for next_seed in children(seed, U, p, lo))
    return sum(visit((0, 0), 1, i, 0) for i in range(n))


def direct(label):
    count = 0
    for y in range(1, isqrt(label//2)+1):
        x = isqrt(label-y*y)
        count += x*x+y*y == label and x > y
    return count


def pruning():
    forward, backward = Counter(), Counter()
    for a, primes in ((5, (7,)), (7, (7,)), (7, (5, 7))):
        D, W, labels = population(a, prod(primes))
        order = (3,)*((a+1)//2)+primes
        n = ceil_div(D+24, W)
        seeds = sum(1 for _ in low_pairs(W, labels[0]))
        for start in ([0, len(labels)//2] if a == 5 else [len(labels)//2]):
            lo, hi = labels[start:start+2]
            expected = direct(lo)+direct(hi)
            for factors, stats in ((order, forward), (order[::-1], backward)):
                stats["full leaves"] += n*seeds
                actual = tree(factors, n, lo, hi, stats)
                assert actual == expected
                stats["points"] += actual
    for counts in (forward, backward):
        assert counts["cuts"] and counts["leaves"] < counts["full leaves"]
    print("Tree in ascending then descending prime order", dict(forward), dict(backward))


def auxiliary(lattice, U, M, target):
    """Select one lift modulo 8*M*U². Replay M's are powers of two."""
    base, a, b = lattice
    modulus = 8*M
    root = next(x for x in range(1, modulus, 4) if (x*x+4-target) % modulus == 0)
    inverse = pow(U*U, -1, modulus)
    origin = tuple(x+U*U*((r-x)*inverse % modulus) for x, r in zip(base, (root, 2)))
    first = tuple(4*M*x for x in a)
    second = tuple(4*M*x for x in b)
    assert determinant(first, second) == 16*M*M*U**3
    assert (dot(origin, origin)-target) % (modulus*U*U) == 0
    return origin, first, second


def witness(coset, n, i, scaled):
    """Find one prefix point in a slice with upper squared radius scaled/512."""
    origin, a, b = coset
    normal = (2*n, 2*i+1)
    u, v = dot(normal, a), dot(normal, b)
    g = gcd(u, v)
    r = pow(u//g, -1, v//g)
    s = (g-r*u)//v
    across = advance((r*a[0], r*a[1]), b, s)
    along = advance((v//g*a[0], v//g*a[1]), b, -u//g)
    assert dot(normal, across) == g and dot(normal, along) == 0
    assert determinant(along, across) == determinant(a, b)
    top = isqrt(scaled*dot(normal, normal)//512)
    line = advance(origin, across, (top-dot(origin, normal))//g-1)
    length2 = dot(along, along)
    limit = isqrt(scaled*length2//512-determinant(along, line)**2)
    return advance(line, along, (limit-dot(line, along))//length2)


def occupancy():
    P = 385
    stats = Counter()
    for a in (13, 15):
        D, W, labels = population(a, P)
        step = labels.step
        for k in (2, 16, 65_536):
            if k > len(labels):
                continue
            n = ceil_div(D+24*(k-1), W)
            assert 4*n*W <= 9*D
            for t in (0, (len(labels)-k)//2, len(labels)-k):
                target = labels[t]
                top = labels[t+k-1]
                for U in range(1, P//16+1):
                    if W % U:
                        continue
                    for M in (1, 2, 4, 16, 64):
                        if (16*U)**5*M**3 > P**5:
                            continue
                        for lattice in lattices(U, target):
                            coset = auxiliary(lattice, U, M, target)
                            seed = tuple(x % U for x in lattice[0])
                            for i in range(n):
                                point = witness(coset, n, i, 512*top)
                                x, y = point
                                assert 0 < n*y-i*x < x and x > y > 0
                                assert (x % U, y % U) == seed
                                norm = dot(point, point)
                                assert (norm-target) % (8*M*U*U) == 0
                                assert 0 <= 512*(top-norm) < step
                                stats["witnesses"] += 1
                                stats["extra modulus"] += M > 1
                                stats["both nonunits"] += gcd(seed[0], U) > 1 and gcd(seed[1], U) > 1
                                stats["relaxation only"] += (norm-target) % step != 0
    assert stats["extra modulus"] and stats["both nonunits"] and stats["relaxation only"]
    D, W, labels = population(15, P)
    U, M, target = 15, 2, labels[len(labels)//2]
    n = ceil_div(D+24, W)
    i = n//2
    lattice = next(lattices(U, target))
    seed = tuple(x % U for x in lattice[0])
    coset = auxiliary(lattice, U, M, target)
    for j in range(1, 513):
        upper = 512*target+j*labels.step
        point = witness(coset, n, i, upper)
        x, y = point
        assert (x % U, y % U) == seed
        assert (dot(point, point)-target) % (8*M*U*U) == 0
        assert 0 < n*y-i*x < x and 0 <= upper-512*dot(point, point) < labels.step
        stats["slices"] += 1
    print("Constructed full-start points", dict(stats))


if __name__ == "__main__":
    pruning()
    occupancy()
