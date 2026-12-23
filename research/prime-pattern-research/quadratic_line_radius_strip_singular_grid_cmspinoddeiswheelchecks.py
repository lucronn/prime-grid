"""Small independent controls for affine masks, orbits and exact shells."""

from collections import Counter, defaultdict
from math import gcd, isqrt

from quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein import factor


def xor_control(b):
    size = 1 << (b-1)
    z = 1 << (b//2-1)
    even = b % 2 == 0
    top = size//2
    stats = Counter()
    # Tabulate from the quadratic predicate, without a lifting formula.
    graph = [dict() for _ in range(2*size)]
    for r in range(size):
        for a in range(size):
            graph[(4*a*a+2*a+r*r) % (2*size)][r] = a
    # Every subgroup has a projection step h, a vertical period p
    # and a displacement t in a when r advances by h.
    groups = []
    for j in range(b):
        h = 1 << j
        for k in range(b):
            p = 1 << k
            for t in range(0, p, max(1, p*h//size)):
                groups.append((h, p, t))
    for f in graph:
        assert len(f) == top
        endpoints = []
        for i, (r, a) in enumerate(f.items()):
            endpoints.append((r, a, 1 << i))
            if even:
                assert (2*f[(r+z) % size]-a-f[(r+2*z) % size]) % size == top
                stats["chords"] += 1
        bound = (1+even)*top//z
        best = 0
        for h, p, t in groups:
            # Each coset has a syndrome (r mod h, a−t floor(r/h) mod p).
            hits = defaultdict(int)
            for r, a, bit in endpoints:
                origin = r % h, (a-t*(r//h)) % p
                partner = r % h, (a+top-t*(r//h)) % p
                hits[origin] ^= bit
                hits[partner] ^= bit
                if even:
                    other = (r+2*z) % size
                    chord = other % h, (f[other]+top-t*(other//h)) % p
                    hits[origin] ^= bit << top
                    hits[chord] ^= bit << top
            best = max(best, max(mask.bit_count() for mask in hits.values()))
            stats["cosets"] += h*p
        assert best == bound
        # Normalize a primitive row to (1,w) or (u,1) with u even.
        rows = [(1, w) for w in range(2*size)]+[(u, 1) for u in range(0, 2*size, 2)]
        for u, w in rows:
            counts = Counter((u*a+w*r) % size for r, a, _ in endpoints)
            assert max(counts.values())*z <= top
            lifts = Counter((u*i+w*j) % 2 for i in (0, 1) for j in (0, 1))
            assert lifts[0] == lifts[1] == 2
            stats["rows"] += 1
    print("Binary tests", b, dict(stats))
    return stats


def power(n, e):
    return 17*n+24*e+1, 12*n+17*e+1


def reflect(n, e):
    return 3*n+4*e, -2*n-3*e


def oriented(u, v):
    assert u % 4 == 1 and v % 2 == 0
    return (u*u+v*v-1)//4, (v*v+2*u*v-u*u+1)//8


def representative(n, e):
    # The two adjacent reflections generate the dihedral orbit.
    while True:
        left = reflect(n, e)
        right = power(*left)
        lower = min(left, right)
        if lower[0] >= n:
            return n, e
        n, e = lower


def pell(series):
    terms = {(n, e) for n, row in series.items() for e, _ in row}
    square_terms = set()
    for u in range(-63, 65, 4):
        for v in range(-64, 65, 2):
            if u*u+v*v > 4097:
                continue
            base = oriented(u, v)
            square_terms.add(base)
            assert power(*base) == oriented(u+2*v, 2*u+5*v)
            assert reflect(*base) == oriented(u+2*v, -v)
            assert representative(*base) == representative(*power(*base))
            assert representative(*base) == representative(*reflect(*base))
    assert square_terms == terms
    source = {(n, e) for n, e in terms if n % 2 == 0}
    target = terms-source
    common = {power(n, e) for n, e in source} & target
    assert 0 < len(common) < len(target)
    for n, e in target:
        x, y = n-1, e-1
        original = 17*x-24*y, 17*y-12*x
        assert original[0] % 2 == 0 and power(*original) == (n, e)
        assert (original in source) == ((n, e) in common)
    print("Pell terms, even, odd, common after cut", len(terms), len(source), len(target), len(common))
    stats = Counter()
    for k in range(1, 8):
        mod = 1 << k
        image = [(n, e) for n in range(mod) for e in range(mod)]
        for t in range(1, mod+1):
            image = [(x % mod, y % mod) for x, y in (power(*pair) for pair in image)]
            one_class = image[0][0] == image[1][0]
            assert one_class == (t % (1 << max(0, k-3)) == 0)
            assert all((x == i//mod) == (t == mod) for i, (x, _) in enumerate(image))
            if t == mod:
                assert all((x, y) == divmod(i, mod) for i, (x, y) in enumerate(image))
            stats["maps"] += 1
            stats["labels"] += len(image)
    print("Pell sections", dict(stats))
    return {point: representative(*point) for point in terms}


def complete(period, m):
    mod = 1 << m
    entries = []
    for u in range(1, period, 4):
        for v in range(0, period, 2):
            n, e = oriented(u, v)
            entries.append((n, e, 4*n+1))
    full = Counter()
    for n, e, radius in entries:
        for j, f, other in entries:
            full[(radius+3*other) % period, n % mod, e % mod, (e-3*f) % mod] += 1
    by_q = Counter()
    for (q, _, _, _), count in full.items():
        by_q[q] += count
    assert all(count*mod**3 == by_q[q] for (q, _, _, _), count in full.items())
    assert len(full) == len(by_q)*mod**3
    if period & (period-1) == 0:
        k = period.bit_length()-1
        assert set(full.values()) == {1 << (3*k-4-3*m)}
    return len(full), sum(full.values())


def shells(series, representatives):
    stats = Counter()
    occupied = Counter()
    moments = Counter()
    for y in range(2, 2049, 2):
        if y % 3 == 0:
            continue
        height = y//2-1
        odd = y//(y & -y)
        total = (y & -y)//2*sum(j for j in range(1, odd+1) if odd % j == 0)
        orbit = Counter()
        fine = Counter()
        for j in range(height//3+1):
            n = height-3*j
            for e, _ in series.get(n, ()):
                for f, _ in series.get(j, ()):
                    g = e-3*f
                    assert (4*g+1) % 3 and (4*g+1)**2 < 2*y*y
                    orbit[representatives[n, e], representatives[j, f]] += 1
                    fine[n % 16, e % 8, g % 8] += 1
        assert sum(fine.values()) == total
        assert max(orbit.values()) <= 4
        stats["max orbit"] = max(stats["max orbit"], max(orbit.values()))
        stats["orbits"] += len(orbit)
        stats["shells"] += 1
        stats["pairs"] += total
        for m in (1, 2, 3):
            mod = 1 << m
            cells = Counter()
            for (n, e, g), count in fine.items():
                cells[n % mod, e % mod, g % mod] += count
            num = mod**3
            error = num*sum(c*c for c in cells.values())-total*total
            empty = num-len(cells)
            assert num*error == sum((num*c-total)**2 for c in cells.values())+empty*total**2
            if m == 3:
                assert error <= 2*num*sum(c*c for c in fine.values())-total*total
            occupied[m] += len(cells)
            moments[m] += error
    print("Shells", dict(stats), "occupied", dict(occupied), "scaled variance", dict(moments))


if __name__ == "__main__":
    census = Counter()
    for depth in range(3, 8):
        census.update(xor_control(depth))
    print("Combined", dict(census))
    inputs = factor(1024)
    reps = pell(inputs)
    boxes = [complete(period, m) for period, m in ((8, 1), (16, 1), (16, 2), (24, 1),
                                                  (32, 3), (40, 1), (48, 2), (80, 2))]
    print("Complete active fibers, points", sum(a for a, _ in boxes), sum(b for _, b in boxes))
    shells(inputs, reps)
