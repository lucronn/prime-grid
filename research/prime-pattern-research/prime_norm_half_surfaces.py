"""Local algebraic supports, translated clusters, and valuation-gate boundaries."""

from collections import Counter, defaultdict
from itertools import combinations, product
from math import comb

from flint import fmpz_mat

from prime_norm_half_flow import components, norm
from prime_norm_half_quotient import local, ord2


def filtration(d, h):
    return sum(comb(h-j*d+2, 2) for j in range(1, h//d+1))


def evaluation(points, h):
    return fmpz_mat([[x**i*y**(t-i) for t in range(h+1) for i in range(t+1)]
                     for x, y in points])


def determinants():
    stats = Counter()
    for d, lead, offset in product((1, 2, 3), (1, 2, 4), (-5, 0, 7)):
        h = 2*d
        size = comb(h+2, 2)
        exponent = filtration(d, h)
        for bits in (3, 17, 128):
            step = 2**bits
            # Triangular sites ensure independence before and after the nonlinear shear.
            points = [(i+offset, lead*i**d+offset+j*step)
                      for i in range(h+1) for j in range(h-i+1)]
            assert len(points) == size
            determinant = int(evaluation(points, h).det())
            assert determinant and ord2(determinant) >= bits*exponent
            stats["wide"] += 1
            stats["degree drop"] += lead % 2 == 0
            stats["overcharge"] += ord2(determinant) < bits*filtration(1, h)
            # A single row of lifts tests the case in which a narrow archimedean
            # box is large enough for many distinct points but excludes other lifts.
            points = [(i+offset, lead*i**d+offset) for i in range(size+3)]
            p = max(abs(a) for point in points for a in point).bit_length()
            cost = p*h*(h+1)*(h+2)//3+size*size.bit_length()
            high = cost//exponent+1
            assert high*exponent > cost
            assert evaluation(points, h).rank() < size
            stats["narrow"] += 1
    # Generic lifts avoid the repeated x-coordinates of the triangular
    # control. The quadratic term drops out on reduction modulo two.
    for bits in (4, 16, 64):
        q = 2**bits
        points = [(x, 2*x*x+q*((x**3+5*x+3) % 37)) for x in range(15)]
        det = int(evaluation(points, 4).det())
        assert det and ord2(det) >= bits*filtration(2, 4)
        stats["overcharge"] += ord2(det) < bits*filtration(1, 4)
        stats["generic lifts"] += 1
    assert stats["overcharge"]
    print("monomial matrices", dict(stats))


def arc_boxes():
    # Integer triplets on a fixed ellipse must have a nonzero area.
    rows = defaultdict(list)
    for r, s in product(range(-90, 91), range(-31, 32)):
        rows[31+32*norm((r, s))].append((r, s))
    stats = Counter()
    for label, row in rows.items():
        for (x, y), (a, b), (u, v) in combinations(row, 3):
            det = abs((a-x)*(v-y)-(b-y)*(u-x))
            width = max(max(x, a, u)-min(x, a, u), max(y, b, v)-min(y, b, v))
            assert det > 0
            assert 4*128**2*3*det**2*label <= (32*width)**6
            stats["triples"] += 1
    assert stats["triples"]
    print("ellipse arcs", dict(stats))


def close_components(points, gap):
    # Indices keep coincident points distinct.
    remaining = set(range(len(points)))
    while remaining:
        cluster = {remaining.pop()}
        stack = list(cluster)
        while stack:
            x, y = points[stack.pop()]
            adjacent = {j for j in remaining if max(abs(points[j][0]-x), abs(points[j][1]-y)) <= gap}
            remaining -= adjacent
            cluster |= adjacent
            stack.extend(adjacent)
        yield [points[i] for i in cluster]


def shifted_clusters():
    stats = Counter()
    sites = [(-5, 0), (-4, 1), (0, 0), (1, 0), (5, -1), (32, 0), (33, 0), (37, -1)]
    for mask in range(256):
        if not mask.bit_count() % 2:
            continue
        sources = [p for j, p in enumerate(sites) if mask >> j & 1]
        translated = [(x-32, y) for x, y in sources]
        changed = sources+translated
        assert 32 > len(sources)*2
        clusters = list(close_components(changed, 2))
        assert any(len(c) % 2 for c in clusters)
        stats["panels"] += 1
        stats["coincident"] += len(set(changed)) < len(changed)
        core = next(c for c in clusters if len(c) % 2)
        for side in (8, 16):
            legal = 0
            for dx, dy in product(range(side), repeat=2):
                if any((x-dx) % side in (0, side-1) or (y-dy) % side in (0, side-1) for x, y in core):
                    continue
                cells = Counter(((x-dx)//side, (y-dy)//side) for x, y in core)
                assert any(n % 2 for n in cells.values())
                legal += 1
            assert legal >= side*side-4*len(core)*side
            stats["safe offsets"] += legal
    # A long alternating chain can traverse one full period if local
    # crowding is left unrestricted. Both end copies then match nearby.
    chain = [(2*j, 0) for j in range(17)]
    changed = chain+[(x-32, y) for x, y in chain]
    assert all(len(c) % 2 == 0 for c in close_components(changed, 2))
    print("translated clusters", dict(stats))


def contact_test():
    stats = Counter()
    steps = ((0, 0), (-1, 0), (0, -1))
    for length in range(1, 8):
        for v in (0, 2, 7):
            offsets = [(j, 0) for j in range(length)]+[(0, v+1)]
            factors = {(x+u, y+w) for x, y in offsets for u, w in steps}
            nodes = defaultdict(set)
            for a, b in factors:
                for i in range(-25, 26):
                    nodes[i, (i-a)**2+b].add((a, b))
            lines = (-1, 0, v, v+1)
            contacts = {p for p, names in nodes.items() if len(names) > 1 or p[1] in lines}
            assert len(contacts) <= comb(len(factors), 2)+2*len(factors)*len(lines)
            edges = []
            for p, names in nodes.items():
                if not names.intersection(offsets) or not -23 <= p[0] <= 23:
                    continue
                for dx, dy in steps[1:]:
                    q = p[0]+dx, p[1]+dy
                    if p in contacts or q in contacts:
                        stats["touching"] += 1
                    else:
                        edges.append((p, q))
            for component, odd in components(edges):
                centers = {(x-a, y-b) for x, y in component for a, b in nodes[x, y]}
                assert len(centers) == 1
                assert len(component) <= len(factors)
                assert not len(odd) % 2
                stats["nonlinear components"] += 1
                stats["multiple edges"] += len(component) > 2
    assert stats["touching"] and stats["multiple edges"]
    print("contacts", dict(stats))


def observation(x, bits):
    if not x:
        return None
    v = ord2(x)
    return v, (x >> v) % (2**bits)


def boundary():
    stats = Counter()
    for coeffs, bits in product(product(range(-2, 3), repeat=3), range(1, 5)):
        for start in (0, -47):
            period = 64
            reduced = period >> (bits-1)
            a, b, c = coeffs
            def sample(x):
                return observation(a+x*(b+c*x), bits)

            survivors = set()
            if any(coeffs):
                survivors = {x for x in range(reduced) if local(coeffs, x, reduced)}
            assert len(survivors) <= 2
            full = Counter()
            sparse = Counter()
            for x in range(start, start+period):
                left, right = sample(x), sample(x+period)
                full[left] += 1
                full[right] += 1
                if x % reduced in survivors:
                    sparse[left] += 1
                    sparse[right] += 1
                    stats["kept pairs"] += 1
                else:
                    assert left == right
                    stats["removed pairs"] += 1
                if left != right and not local(coeffs, x % period, period):
                    stats["wrong precision"] += 1
            assert all((full[v]-sparse[v]) % 2 == 0 for v in full)
            stats["lines"] += 1
    assert stats["wrong precision"]
    print("unit-bit boundaries", dict(stats))


def physical():
    k, p = 166_096_420, 590
    t = k-15
    d = 2**17
    for j in (1, 2, 3, 15, 257, d):
        assert filtration(j, 32*j) == 5208*j*j+744*j+32
        h = 32*j
        assert comb(h+2, 2) <= 561*j*j
        assert h*(h+1)*(h+2)//3 <= (10923*j+1046)*j*j
    assert 561*d*d < 2**44
    for count, limit, bits in ((2**67, d, 192), (2**67, d, 128)):
        depth = t-bits+1
        ceiling = p*(10923*limit+1046)+44*561
        assert 5208*depth > ceiling
        total = count*limit
        degree = 32*total
        exceptional = 5*degree**2
        width = 4*degree*total*2**(bits-1)+8*degree+8
        band = (exceptional+1)*width+2
        assert 4*2**25*(band+3) < 2**(p-2)
        print("unit bits, determinant slack, shell bit length", bits, 5208*depth-ceiling, band.bit_length())
    assert t > p+40
    assert 3*(5+39+p) < k-14
    assert (2**13+2)*2*2**23 < 2**38
    assert 2*2**23*2 == 2**25
    assert (2**67)/(320*10**9*8) > 667*86400


if __name__ == "__main__":
    determinants()
    arc_boxes()
    shifted_clusters()
    contact_test()
    boundary()
    physical()
