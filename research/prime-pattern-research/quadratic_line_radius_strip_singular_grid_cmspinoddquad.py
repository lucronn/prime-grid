"""Integral doubling for the normalized raw theta count and its ternary fibers."""

from collections import Counter
from math import gcd, isqrt, prod

from quadratic_line_radius_strip_singular_grid_cmspinoddmass import form
from quadratic_line_radius_strip_singular_grid_cmspinoddneighbor import character, physical, shell
from quadratic_line_radius_strip_singular_grid_cmspintail import factors


def orient(node):
    return node if node[0] % 4 == 1 else tuple(-v for v in node)


def step(node, e):
    a, b, c, d = node
    return orient(((a-5*b)//2-e*c, (a+b)//2-e*d,
                   (a+e*(c+5*d))//2, (b+e*(d-c))//2))


def invert(node):
    a, b, c, d = node
    nums = a+5*b+2*c, b-a+2*d, c-5*d-a, c+d-b
    assert all(v % 4 == 0 for v in nums)
    u, v, w, t = (n//4 for n in nums)
    e = 1 if (u*w+5*v*t) % 4 == 1 else -1
    return orient((u, v, e*w, e*t)), e


def direct(y):
    bound = 4*y
    tuples = set()
    for a in range(1-4*((isqrt(bound)+1)//4), isqrt(bound)+1, 4):
        limit = isqrt((bound-a*a)//5)
        for b in range(1-2*((limit+1)//2), limit+1, 2):
            left = bound-a*a-5*b*b
            top = isqrt(left//10)
            for d in range(-top, top+1):
                if (b-a+2*d) % 4:
                    continue
                rest = left-10*d*d
                c = isqrt(rest//2)
                if 2*c*c == rest:
                    for signed in {c, -c}:
                        if (a*signed+5*b*d) % 4 == 1:
                            tuples.add((a, b, signed, d))
    return tuples


def project(node, y):
    a, b, c, d = node
    q, x = form(*node)
    assert q == 4*y and x % 4 == 1
    return c*c+5*d*d-y, x, b*c-a*d


def ternary(point, e):
    z, x, w = point
    return z+e*((x-5*w)//2), -z-e*((3*x+5*w)//2), -z+e*((x-w)//2)


def fiber(content):
    return prod(j+1 if character(-5, p) == 1 else int(j % 2 == 0)
                for p, j in factors(content))


def low_bound(m, h):
    degree = h-1
    for p, j in factors(m):
        power = (j+1) & -(j+1)
        degree += (power-1)*(2 if p % 4 == 1 else 1)
    return degree


def check_shell(nodes, m, h, stats):
    y = m << h
    assert nodes == direct(y)
    expected = prod((p**(e+1)-1)//(p-1) for p, e in factors(m))
    assert len(nodes) == expected << (h-1)
    vectors = Counter(project(node, y) for node in nodes)
    ordinary = Counter()
    counts = Counter()
    for v in shell(y):
        z, x, w = physical(v)
        key = (-z if h == 1 else z, x, w)
        weight = vectors.pop(key, 0)
        content = gcd(*key)
        assert weight == fiber(content)
        assert weight % 2 == (isqrt(content)**2 == content)
        stats["vector checks"] += 1
        stats["empty fibers"] += not weight
        stats["multiple fibers"] += weight > 1
        counts[x] += weight
        ordinary[x] += 1
    assert not vectors
    for bits in range(2, 9):
        mask = (1 << bits)-1
        obtained = Counter(form(*node)[1] & mask for node in nodes)
        weighted = Counter()
        plain = Counter()
        for x, weight in counts.items():
            weighted[x & mask] += weight
            plain[x & mask] += ordinary[x]
        assert obtained == weighted
        stats["bins"] += 1 << (bits-2)
        stats["ordinary differences"] += sum((plain[i]-weighted[i]) % 2 for i in plain)
    degree = low_bound(m, h)
    for j in range(degree):
        assert sum(n for x, n in counts.items() if ((x-1)//4) & j == j) % 2 == 0
    stats["coefficients"] += degree
    stats["tuples"] += len(nodes)
    stats["shells"] += 1


def replay(centers):
    stats = Counter()
    for m in centers:
        nodes = direct(2*m)
        for h in range(1, (512//m).bit_length()):
            if h > 1:
                following = set()
                for node in nodes:
                    for e in (-1, 1):
                        child = step(node, e)
                        assert invert(child) == (node, e)
                        point = project(node, m << (h-1))
                        assert project(child, m << h) == ternary(point, e)
                        stats["edges"] += 1
                        stats["wrong sign"] += e*form(*child)[1] % 4 != 1
                        following.add(child)
                assert len(following) == 2*len(nodes)
                nodes = following
            check_shell(nodes, m, h, stats)
    print(dict(stats))


if __name__ == "__main__":
    replay((1, 3, 7, 9, 11, 13, 17, 19))
    replay((21, 23, 27, 29, 33, 37, 49, 77))
