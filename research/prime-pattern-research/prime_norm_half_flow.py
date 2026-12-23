"""Dyadic separation, neighboring edge origins and translated parity paths."""

from collections import Counter, defaultdict, deque
from itertools import product, combinations

from prime_norm_half_jump import first, second
from prime_norm_half_quotient import ord2, parity


DIRECTIONS = ((1, 0), (0, 1), (1, -1))
BOUNDS = (4, 16, 4)


def norm(point):
    r, s = point
    return first(r)+second(s)


def move(p, offset):
    return p[0]+offset[0], p[1]+offset[1]


def separation():
    stats = Counter()
    for bits in range(3, 7):
        m = 2**bits
        graph = defaultdict(list)
        for p in product(range(m), repeat=2):
            graph[norm(p) % m].append(p)
        for target, points in graph.items():
            assert len(points) == m
            for a, b in product(range(-4, 5), repeat=2):
                if a == b == 0:
                    continue
                hits = []
                for r, s in points:
                    delta = norm((r+a, s+b))-norm((r, s))
                    assert delta == a*(4*r+1)+b*(48*s+9)+2*a*a+24*b*b
                    if delta % m == 0:
                        assert a and b and ord2(a) == ord2(b)
                        hits.append(r)
                        stats["omission errors"] += (delta-2*a*a) % m != 0
                    stats["comparisons"] += 1
                if hits:
                    period = 2**max(0, bits-ord2(a)-2)
                    assert len(set(r % period for r in hits)) == 1
                    if period*2 <= m and len(set(r % (2*period) for r in hits)) > 1:
                        stats["one-bit failures"] += 1
                    stats["occupied classes"] += 1
    assert stats["one-bit failures"] and stats["omission errors"]
    print("displacements", dict(stats))


def components(edges):
    graph = defaultdict(set)
    for a, b in edges:
        graph[a].add(b)
        graph[b].add(a)
    seen = set()
    for start in graph:
        if start in seen:
            continue
        queue = deque([start])
        seen.add(start)
        points = set()
        while queue:
            p = queue.popleft()
            points.add(p)
            for q in graph[p]:
                if q not in seen:
                    seen.add(q)
                    queue.append(q)
        odd = {p for p in points if len(graph[p]) % 2}
        assert len(odd) % 2 == 0
        yield points, odd


def origins():
    stats = Counter()
    for m in (4, 8, 16, 32, 64):
        grid = list(product(range(m), repeat=2))
        for shift, bound in zip(DIRECTIONS, BOUNDS):
            for sign in (1, -1):
                offset = tuple(sign*x for x in shift)
                counts = Counter((norm(p) % m, norm(move(p, offset)) % m) for p in grid)
                assert max(counts.values()) == min(m, bound)
                stats["direction pairs"] += sum(counts.values())
        if m > 8:
            continue
        for size in (0, 1, 2):
            for allowed in combinations(range(m), size):
                active = {p for p in grid if norm(p) % m in allowed}
                adjacent = set()
                edges = []
                for p in active:
                    for shift in DIRECTIONS:
                        q = tuple(x % m for x in move(p, shift))
                        if q in active:
                            adjacent.update((p, q))
                        if shift != DIRECTIONS[-1]:
                            edges.append((p, move(p, shift)))
                assert len(adjacent) <= 48*size*size
                for vertices, odd in components(edges):
                    origins_here = vertices & active
                    if len(origins_here) >= 2:
                        assert origins_here <= adjacent
                    else:
                        assert len(vertices) == 3 and len(odd) == 2
                        stats["single origins"] += 1
                    stats["components"] += 1
                stats["exceptional sets"] += 1
    print("edge origins", dict(stats))


def divergence():
    stats = Counter()
    # Edges point towards decreasing coordinates. A lower boundary can be a sink.
    grid = list(product(range(-12, 13), repeat=2))
    for side in (4, 8, 16):
        for residue in range(side):
            def potential(point):
                # An ordinary rational function with a single nearby pole
                # outside this finite scalar range, at high dyadic precision.
                target = 276+(residue-276) % side
                return parity(2**16, norm(point)-target+2**16)

            def change(point):
                return potential(point) ^ potential(move(point, (side, 0)))

            edges = []
            for p in grid:
                if change(p):
                    assert norm(p) % side == residue
                    edges.append((p, move(p, (-1, 0))))
                    stats["changed origins"] += 1
            odd = set()
            for vertices, part in components(edges):
                odd.update(part)
                stats["boundary"] += min(r for r, s in vertices) <= -12
            for p in grid:
                if p[0] < 12:
                    assert ((p in odd) == bool(change(p) ^ change(move(p, (1, 0)))))
                    stats["divergences"] += 1
    assert stats["boundary"] and stats["changed origins"]
    print("translated edge rule", dict(stats))


def masks():
    stats = Counter()
    labels = [127+3840*i for i in (0, 1, 2, 2, 3)]
    grid = list(product(range(-32, 32), range(-16, 16)))
    hits = {p: sum(1 << i for i, label in enumerate(labels) if 31+32*norm(p) == label) for p in grid}
    for mask in range(1 << len(labels)):
        source = {p for p, value in hits.items() if (value & mask).bit_count() % 2}
        for step in (1, 2, 4, 8):
            translated = {move(p, (-step, 0)) for p in source}
            changed = source ^ translated
            for p in source:
                if any(q != p and max(abs(a-b) for a, b in zip(p, q)) < 4*step for q in source):
                    stats["nearby controls"] += 1
                    continue
                assert p in changed and move(p, (-step, 0)) in changed
                assert all(p == q or max(abs(a-b) for a, b in zip(p, q)) >= step for q in changed)
                stats["isolated sources"] += 1
            stats["panels"] += 1
        stats["cancellations"] += any(value & mask and p not in source for p, value in hits.items())
    assert stats["isolated sources"] and stats["cancellations"]
    print("vector masks", dict(stats))


def physical():
    k, d, radius = 166_096_420, 117_521_799, 34_000_002
    exponent = k-2*d+2*radius+23+5+1-400
    assert exponent < -900_000
    assert radius < d-4 and k-14 > radius
    assert 24/64 < .5-1/16 and radius-2 == 34_000_000
    assert 365*86400*320*10**9*8 < 2**67
    print("separation exponent, degree lower exponent", exponent, (radius-2)//2-3)
    radius = 58_310_880
    shifted = 2*radius-d+37
    assert shifted < -900_000 and radius < d-4
    print("shifted separation, degree lower exponent", shifted, (radius-2)//2-3)


if __name__ == "__main__":
    separation()
    origins()
    divergence()
    masks()
    physical()
