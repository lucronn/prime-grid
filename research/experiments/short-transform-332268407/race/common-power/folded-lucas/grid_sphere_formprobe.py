"""Alternate positive representation graph and tests of inter-level projections."""
from collections import Counter, defaultdict
from math import gcd, isqrt
from time import process_time

from flint import ctx, fmpz

from grid_sphere_tree import child, parent, tree
from grid_sphere_wedge import LOW_BITS, PRECISION, basis, length, separation
from grid_translate_family import B, R


BOUND = 128
LOST = 20
DEPTH = 2*(R-LOST)-28


def edges(m):
    """One copy of each unordered edge at e=2m+3, with the positive ordinate."""
    layer = [(1, 1, -3)]
    for _ in range(m-1):
        layer = [child(state, sign) for state in layer for sign in (-1, 1)]
    for u, v, w in layer:
        yield -w+2*u, -w-2*u, abs(v)


def signed(x):
    return x if x % 4 == 1 else -x


def literal(e):
    """Directly enumerate the positive x and y of x² + 6y² + z² = 2^e."""
    scale = 1 << e
    points = set()
    for y in range(1, isqrt(scale//6)+1, 2):
        remainder = scale-6*y*y
        for x in range(1, isqrt(remainder//2)+1, 2):
            z = isqrt(remainder-x*x)
            if z*z+x*x != remainder:
                continue
            a, c = signed(x), signed(z)
            if (a-c) % 16 != 4:
                a, c = c, a
            points.add((a, c, y))
    return points


def graph_checks():
    vertices = edge_count = asymmetric = strips = labels = primes = 0
    for m in range(1, 15):
        e = 2*m+3
        graph = list(edges(m))
        assert len(graph) == len(set(graph)) == 1 << (m-1)
        if e <= 19:
            assert set(graph) == literal(e)
        full, primitive = Counter(), Counter()
        for x, z, y in graph:
            assert x*x+z*z+6*y*y == 1 << e
            assert {x % 8, z % 8} == {1, 5} and (x*z) % 3
            state = (x-z)//4, signed(y), -(x+z)//2
            for _ in range(m-1):
                state, _ = parent(state)
            assert state == (1, 1, -3)
            full.update((x, z))
            if gcd(x, y) == 1:
                primitive[z] += 1
            if gcd(z, y) == 1:
                primitive[x] += 1
            asymmetric += (gcd(x, y) == 1) != (gcd(z, y) == 1)
        old_full, old_primitive = Counter(), Counter()
        for u, v, z in tree(m):
            old_full[z] += 1
            if gcd(u, v) == 1:
                old_primitive[z] += 1
        assert (full, primitive) == (old_full, old_primitive)
        vertices += sum(1 for z in range(1, isqrt(1 << e)+1, 2) if z % 3)
        edge_count += len(graph)
        for b in range(1, m):
            r = m+1-b
            if r < 2*b+2:
                continue
            strips += 1
            limit = isqrt(2 << (2*b))
            for j in range(-limit, limit+1):
                z = 1+(j << r)
                if not j % 2 or not z % 3:
                    continue
                truth = bool(fmpz((1 << e)-z*z).is_prime())
                assert primitive[z] % 2 == truth
                labels += 1
                primes += truth
    print("Vertices, unordered edges, one-sided primitive edges",
          vertices, edge_count, asymmetric)
    print("Reduced strips, signed labels, primes", strips, labels, primes)


def projections(bound):
    """Primitive rows with d² and g bounded, g/d² any integral power of two."""
    legs = defaultdict(list)
    for a in range(bound+1):
        limit = isqrt(bound**2-a*a)
        for c in range(-limit, limit+1):
            legs[a*a+c*c].append((a, c))
    for form in (3, 6):
        for d in range(1, bound+1):
            g = (d//(d & -d))**2
            while g <= bound**2:
                for b in range(isqrt(g//form)+1):
                    for a, c in legs[g-form*b*b]:
                        if gcd(a, b, c, d) != 1 or (c == d and a == b == 0):
                            continue
                        yield form, a, b, c, d, g
                g *= 2


def weights(c, d, g):
    h = gcd(g-d*c, d*d-d*c)
    left = (g-d*c)//h
    right = (d*d-d*c)//h
    return left, right, h


def projection_checks():
    """Exercise the full square identity before taking residues."""
    points = {3: [(2*u, v, z) for u, v, z in tree(4)],
              6: [(x, y, z) for x, z, y in edges(4)]}
    seen = set()
    hits = 0
    for form, a, b, c, d, g in projections(8):
        left, right, h = weights(c, d, g)
        total = left+right
        gap = g+d*d-2*d*c
        assert gap == total*h > 0
        for x, y, z in points[form]:
            target, remainder = divmod(a*x+form*b*y+c*z, d)
            if remainder:
                continue
            moment = form*(b*x-a*y)
            weighted = left*z+right*target
            correction = (h*total*left*right+total**2*d*c)*(z-target)**2
            assert (total*moment)**2 == form*(
                total**2*(g-c*c)*(1 << 11)-gap*weighted**2-correction)
            hits += 1
            seen.add((form, (g > d*d)-(g < d*d)))
    assert len(seen) == 6
    print("Reduced exact projection identities", hits)


def target():
    assert (R, B, LOW_BITS) == (166_096_393, 27, 320)
    rows, allowed = Counter(), Counter()
    kernels = set()
    max_loss = 0
    for form, a, b, c, d, g in projections(BOUND):
        multiplicity = (1 if a == 0 else 2)*(1 if b == 0 else 2)
        rows[form] += multiplicity
        left, right, h = weights(c, d, g)
        total = left+right
        gap = g+d*d-2*d*c
        assert gap == h*total > 0
        assert a*a+form*b*b+c*c == g
        assert total**2*2*form*g < 1 << 50
        assert 0 < total < 1 << 16
        delta = -form*gap
        v = (delta & -delta).bit_length()-1
        w = (total & -total).bit_length()-1
        assert v < 20 and w < 16
        kernel = delta >> v
        if v % 2 or kernel % 8 != 1:
            continue
        allowed[form] += multiplicity
        kernels.add(kernel)
        max_loss = max(max_loss, v+2*w+2)
    assert (sum(rows.values()), sum(allowed.values()), len(kernels)) == (192438, 40774, 1116)
    assert max_loss == 28 and R-LOST-16 > LOW_BITS
    assert 12+25+B+(R-DEPTH//2) == 98
    assert 2**196+2**32 < 2**198
    print("Nonidentity rows and rows surviving the local test", dict(rows), dict(allowed))
    print("Distinct negative kernels, lattice depth", len(kernels), DEPTH)
    weakest = 1 << LOW_BITS
    for kernel in sorted(kernels):
        u, v = basis(kernel, DEPTH)
        assert length(u)+length(v) < 2**24
        distance = separation(u, v)
        assert distance > 2**198
        if distance < weakest:
            weakest, closest = distance, kernel
    print("Weakest kernel, squared-length lower bound bits", closest, weakest.bit_length())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    ctx.prec = PRECISION
    started = process_time()
    graph_checks()
    projection_checks()
    target()
    print("CPU seconds", round(process_time()-started, 4))
