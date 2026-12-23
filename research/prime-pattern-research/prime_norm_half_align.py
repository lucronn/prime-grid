"""Winding, short repeat counts and sparse side sums for shifted dyadic levels."""

from collections import Counter, defaultdict
from itertools import product
from math import gcd

from prime_norm_half_flow import move, norm
from prime_norm_half_jump import first, second
from prime_norm_half_quotient import local, parity


def toggle(edges, a, b):
    edges.symmetric_difference_update([tuple(sorted((a, b)))])


def odd_vertices(edges):
    odd = set()
    for edge in edges:
        odd.symmetric_difference_update(edge)
    return odd


def winding_cycles(edges, side, stats):
    """Remove simple cycles, adding their winding numbers modulo two."""
    graph = defaultdict(set)
    for a, b in edges:
        graph[a].add(b)
        graph[b].add(a)
    assert all(len(adj) % 2 == 0 for adj in graph.values())
    winding = 0
    while any(graph.values()):
        start = min(p for p in graph if graph[p])
        path = [start]
        while True:
            options = graph[path[-1]]-set(path[-2:-1])
            p = min(options)
            if p in path:
                break
            path.append(p)
        cycle = path[path.index(p):]+[p]
        height = 0
        for a, b in zip(cycle, cycle[1:]):
            graph[a].remove(b)
            graph[b].remove(a)
            step = (b[1]-a[1]) % side
            assert step in (0, 1, side-1)
            height += -1 if step == side-1 else step
        assert height % side == 0
        if height//side % 2:
            assert len(cycle)-1 >= side
            winding ^= 1
            stats["winding cycles"] += 1
        stats["cycles"] += 1
    return winding


def windings():
    stats = Counter()
    side = 8
    candidates = [(0, 0), (0, 8), (1, -2), (2, 2), (-8, -8), (3, 7), (4, -4), (7, 0)]
    for mask, extras in product(range(256), range(3)):
        source = {p for j, p in enumerate(candidates) if mask >> j & 1}
        target = {move(p, (0, -side)) for p in source}
        # Subtracting a translate of a vertical ray gives this finite path.
        edges = set()
        for x, y in source:
            for j in range(y-side, y):
                toggle(edges, (x, j), (x, j+1))
        for x, y in [(0, -1), (-1, 7)][:extras]:
            square = [(x, y), (x+1, y), (x+1, y+1), (x, y+1), (x, y)]
            for a, b in zip(square, square[1:]):
                toggle(edges, a, b)
        odd = odd_vertices(edges)
        assert odd == source ^ target
        expected = len(source) % 2
        assert sum(y//side for x, y in odd) % 2 == expected
        projected = set()
        for (x, y), (u, v) in edges:
            toggle(projected, (x % side, y % side), (u % side, v % side))
        assert not odd_vertices(projected)
        assert winding_cycles(projected, side, stats) == expected
        stats["panels"] += 1
        stats["overlap"] += bool(source & target)
        stats["even projected empty"] += bool(source) and not projected
    # A true point touching an edge can send one edge directly off the grid.
    one_edge = {((0, -1), (0, 0))}
    assert len(odd_vertices(one_edge)) == 2 and len(one_edge) < side-1
    assert stats["even projected empty"] and stats["overlap"]
    print("winding", dict(stats))


def repeats():
    stats = Counter()
    for bits in range(2, 7):
        side = 2**bits
        levels = defaultdict(list)
        for x, y in product(range(side), repeat=2):
            levels[norm((x, y)) % side].append((x, y))
        for points in levels.values():
            assert len(points) == side
            for shift in ((0, 0), (-3, 5), (2**300+1, -2**350-5)):
                moved = [((x+shift[0]) % side, (y+shift[1]) % side) for x, y in points]
                counts = Counter(((x-u) % side, (y-v) % side)
                                 for x, y in moved for u, v in moved if (x, y) != (u, v))
                for (u, v), count in counts.items():
                    g = gcd(u, side)
                    assert g == gcd(v, side) and count <= 4*g
                stats["ordered pairs"] += sum(counts.values())
                for j in range(bits-1):
                    block = 2**j
                    bound = 2*block
                    short = sum(count for (u, v), count in counts.items()
                                if 0 < u < bound and min(v, side-v) < bound)
                    assert short < 16*block**2
                    stats["short bounds"] += 1
        # A level shifted by −e_1 in its argument and evaluated one
        # column later agrees identically, even after a huge wrap.
        dx = 2**300-1
        for p in levels[0]:
            q = move(p, (1, 0))
            assert norm(move(q, (dx, 0))) % side == 0
            stats["aligned neighbors"] += 1
    for block in (1, 2, 4):
        for word in product(range(block), repeat=2*block):
            assert sum(n*(n-1)//2 for n in Counter(word).values()) >= block
            stats["blocks"] += 1
    # The level x+y=0 has a repeated short displacement at every point.
    side = 128
    path = [(i, -i % side) for i in range(side)]
    assert all((x+y) % side == 0 for x, y in path)
    assert all((x+1) % side == u and (y-1) % side == v
               for (x, y), (u, v) in zip(path, path[1:]+path[:1]))
    assert len(path) > 16
    print("short repeats", dict(stats))


def exceptional(poly, depth, stats):
    queue = [(0, 1)]
    result = set()
    visits = 0
    while queue:
        center, width = queue.pop()
        visits += 1
        if local(poly, center, width) == 0:
            continue
        if width == 2**depth:
            result.add(center)
        else:
            queue.extend(((center, 2*width), (center+width, 2*width)))
    assert len(result) <= len(poly)-1
    assert visits <= 1+2*depth*(len(poly)-1)
    stats["nodes"] += visits
    return result


def inverse(vary_first, value, bits):
    fun, a, b = (first, 4, 1) if vary_first else (second, 48, 9)
    x, known = value % 2, 1
    while known < bits:
        known = min(bits, 2*known)
        modulus = 2**known
        x = (x+(value-fun(x))*pow(a*x+b, -1, modulus)) % modulus
    assert (fun(x)-value) % (2**bits) == 0
    return x


def evaluate(poly, x):
    value = 0
    for c in reversed(poly):
        value = value*x+c
    return value


def sides():
    stats = Counter()
    for bits, axis, origin, fixed in product(range(3, 8), (0, 1), (-49, 0, 33), (-13, 17)):
        length = 2**bits
        half = length//2

        def point(x):
            return (x, fixed) if not axis else (fixed, x)

        atoms = []
        for index, shift in enumerate(((0, 0), (3, -4), (2**130, -2**140+1))):
            target = norm(move(point(origin+(1+index*7) % length), shift))
            z = 2**300
            if index == 0:
                numerator, denominator = (z,), (z-target, 1)
            else:
                u = z//2 if index == 1 else 4
                numerator = (u*(u-target), u)
                denominator = (target*target+u*target+u*u, -2*target-u, 1)
            atoms.append((shift, numerator, denominator))

        def read(x):
            values = []
            for shift, numerator, denominator in atoms:
                scalar = norm(move(point(x), shift))
                values.append(parity(evaluate(numerator, scalar), evaluate(denominator, scalar)))
            a, b, c = values
            return (a | (b ^ c)) ^ ((x % half) == 0)

        pairs = set()
        degree = 0
        for shift, numerator, denominator in atoms:
            degree += len(numerator)+len(denominator)-2
            residues = exceptional(numerator, bits-1, stats) | exceptional(denominator, bits-1, stats)
            other = fixed+shift[1-axis]
            other_value = first(other) if axis else second(other)
            for residue in residues:
                x = inverse(not axis, residue-other_value, bits-1)-shift[axis]
                pairs.add(origin+(x-origin) % half)
                stats["inversions"] += 1
        assert len(pairs) <= degree
        direct = [read(x) for x in range(origin, origin+length)]
        true_pairs = {j for j in range(origin, origin+half)
                      if direct[j-origin] != direct[j+half-origin]}
        assert true_pairs <= pairs
        actual = sum(read(x) ^ read(x+half) for x in pairs) % 2
        assert actual == sum(direct) % 2
        stats["dropped member"] += actual != sum(read(x) for x in pairs) % 2
        stats["pairs"] += len(pairs)
        stats["changing pairs"] += len(true_pairs)
        stats["direct"] += length
        stats["sides"] += 1
        if len(pairs) < half:
            # One extra bit allows an arbitrary singleton outside the candidate set.
            missing = next(x for x in range(origin, origin+half) if x not in pairs)
            assert (missing-origin) % length != (missing+half-origin) % length
            stats["extra bit losses"] += 1
    assert stats["dropped member"] and stats["extra bit losses"]
    print("sides", dict(stats))


def physical():
    k = 166_096_420
    assert (2**22-2**12-1)**2 > 511*2**44//512
    assert 3*3**2 > 4**2
    bits = k-13
    power = (bits-6)//3
    assert 3*power+6 == bits
    assert 365*86400*320*10**9*8 < 2**67
    print("torus bits, lower degree exponent, dense years exponent", bits, power, power-67)


if __name__ == "__main__":
    windings()
    repeats()
    sides()
    physical()
