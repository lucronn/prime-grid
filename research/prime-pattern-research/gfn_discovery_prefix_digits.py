"""Exact controls for a two-state additive discrepancy bound."""

from collections import Counter
from cmath import exp
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import gcd, isqrt, tau


def constants():
    # All calculations are on upper or lower bounds for logarithms, in bits.
    half_width = 166_096_403
    index_bits = 24 + 369
    gap = 65_536
    loss = 100_000
    orbit_loss = 1 + gap + index_bits
    assert 2 * orbit_loss < 132_000
    assert half_width - index_bits - gap // 2 > 150_000_000
    assert 2 + 2 * index_bits < 132_000
    assert half_width - 150_000_000 > loss
    rho = 2 * loss + 1
    assert 2 * (rho + 4) < 150_000_000
    k = 16 + 4 * 132_000 + 14 * rho
    upper = 24 + 41 * k + 8 * rho
    lower = 150_000_000 - rho - 6
    assert upper < lower
    assert 3 + 333_192_839 * Fraction(70, 100) < 2**28
    margins = [loss - bits - 2 - 28 * (2 + windows)
               for bits, windows in ((95_000, 4), (3_000, 3_000))]
    assert min(margins) > 4800
    print("Growth logs, digit margins", k, upper, lower, margins)


def prefixes(h):
    return [h >> j for j in range(h.bit_length() - 1, 0, -1)]


def exponent_controls():
    counts = Counter()
    for h in range(3, 1024, 2):
        for (i, a), (j, b) in combinations(enumerate(prefixes(h)), 2):
            gap = j - i
            c = b - (a << gap)
            for shift in (1, 4, 9):
                n = h << shift
                assert gcd(a, n)**2 < n and gcd(b, n)**2 < n
                assert gcd(b - a, n)**2 < n << gap
                assert c == 0 or gcd(a, b, n) <= c
                if a == 1:
                    assert gcd(b - 1, n)**2 < 2 * n
                counts["pairs"] += 1
                counts["zero"] += c == 0
                counts["initial"] += a == 1
    print("Exponent checks", dict(counts))


def dense_graph_controls():
    tested = 0
    for n in range(1, 5):
        edges = list(combinations_with_replacement(range(n), 2))
        for mask in range(1 << len(edges)):
            adj = [set() for _ in range(n)]
            for bit, (x, y) in enumerate(edges):
                if mask >> bit & 1:
                    adj[x].add(y)
                    adj[y].add(x)
            tested += 1
            total = sum(map(len, adj))
            if not total:
                assert not any(adj)
                continue
            rho = Fraction(total, n**2)
            common = {(x, z): len(adj[x] & adj[z]) for x, z in product(range(n), repeat=2)}
            bad = {pair for pair, count in common.items() if count < n * rho**2 / 64}

            def score(vertices):
                pairs = sum(x in vertices and z in vertices for x, z in bad)
                return len(vertices)**2 - 16 * pairs

            v = max(adj, key=score)
            a = {x for x in v if 4 * sum((x, y) in bad for y in v) <= len(v)}
            assert len(v) >= rho * n / 2 and len(a) >= rho * n / 4
            walk_floor = rho**5 * n**3 / 2**14
            for x, z in product(a, repeat=2):
                walks = sum(common[x, y] * common[y, z] for y in v)
                assert walks >= walk_floor
            differences = {x - y for x in a for y in a}
            labels = {x - y for x in range(n) for y in adj[x]}
            assert len(differences) * walk_floor <= len(labels)**4
    print("Graphs including empty", tested)


def prime(p):
    assert all(p % j for j in range(2, isqrt(p) + 1))


def check_pivot(p, points, stats):
    # Use the same small subset for literal collisions and the ratio-set test.
    g = sorted(points)[:6]
    diffs = {(x - u, y - v) for (x, y), (u, v) in product(g, repeat=2)}
    inverses = {(pow(x, -1, p), pow(y, -1, p)) for x, y in diffs if x and y}
    if not inverses:
        stats["no unit"] += 1
        return
    ratios = {(a * x % p, b * y % p) for a, b in diffs for x, y in inverses}
    if all(a == b for a, b in ratios):
        stats["line"] += 1
        return
    if len(ratios) == p * p:
        stats["full"] += 1
        choices = ratios
    else:
        outside = next((r for (a, b), (c, d) in product(ratios, repeat=2)
                        if (r := ((a+c) % p, (b+d) % p)) not in ratios), None)
        assert outside is not None
        choices = [outside]
        stats["proper"] += 1
    f = min(len({x for x, _ in points}), len({y for _, y in points}),
            len({x * pow(y, -1, p) % p for x, y in points}))
    total_unit = 0
    for a, b in choices:
        counts = Counter()
        unit = nonunit = 0
        for x, y in product(g, repeat=2):
            counts[(x[0]-a*y[0]) % p, (x[1]-b*y[1]) % p] += 1
        for (u, v), (w, z) in product(diffs, repeat=2):
            if (u-a*w) % p or (v-b*z) % p:
                continue
            multiplicity = sum((x-u, y-v) in g for x, y in g)
            multiplicity *= sum((x-w, y-z) in g for x, y in g)
            if w and z:
                unit += multiplicity
            else:
                nonunit += multiplicity
        assert unit + nonunit == sum(n*n for n in counts.values())
        assert nonunit * f <= 2 * len(g)**2 * len(points)
        assert (a, b) in ratios or unit == 0
        assert len(counts) * (unit + nonunit) >= len(g)**4
        total_unit += unit
        stats["pivot collisions"] += 1
    assert total_unit <= len(g)**4


def orbit_controls():
    stats = Counter()
    for p in (17, 41, 73, 97, 193, 257):
        prime(p)
        for a, b in ((1, 2), (1, 3), (2, 5), (3, 7), (4, 9), (2, 2)):
            points = {(pow(x, a, p), pow(x, b, p)) for x in range(1, p)}
            assert len(points) * gcd(a, b, p - 1) == p - 1
            projections = ({x for x, _ in points}, {y for _, y in points},
                           {y * pow(x, -1, p) % p for x, y in points})
            for e, image in zip((a, b, b - a), projections, strict=True):
                assert len(image) * gcd(e, p - 1) == p - 1
                stats["images"] += 1
            assert all(x == y for x, y in points) == (a == b)
            check_pivot(p, points, stats)
    check_pivot(3, set(product((1, 2), repeat=2)), stats)
    assert stats["full"] and stats["proper"] and stats["line"] == 6
    print("Orbit controls", dict(stats))


def reduced_field(core, q):
    p = (2 * core)**2 + 1
    prime(p)
    assert all(pow(3, (p-1)//r, p) != 1 for r in (2, q))
    m = 2*q
    size = (p-1)//m
    exponents = prefixes(core**2//q)
    stats = Counter()
    missing = []
    for (i, a), (j, b) in combinations(enumerate(exponents), 2):
        x, y = pow(3, a, p), pow(3, b, p)
        sx, sy = pow(x, m, p), pow(y, m, p)
        orbit = size // gcd(a, b, size)
        cells = set()
        for _ in range(orbit):
            cells.add((x % 4, y % 4))
            x, y = x * sx % p, y * sy % p
        assert (x, y) == (pow(3, a, p), pow(3, b, p))
        zero = b == a << (j - i)
        stats["zero" if zero else "mixed"] += 1
        if len(cells) < 16:
            missing.append((a, b, sorted(set(product(range(4), repeat=2)) - cells)))
    print("Prime, witnesses, pairs, missed", p, size, dict(stats), missing)


def fourier(sequence, period):
    roots = [exp(-1j*tau*j/period) for j in range(period)]
    return [sum(roots[j*k % period] for k in sequence)/period for j in range(period)]


def parameter_controls():
    assert 100_000 - 60_000 - 30_000 - 3 - 28*9 == 9745
    stats = Counter()
    worst = 0
    for p in (17, 41, 73, 97, 193, 257):
        n = p-1
        h = next(g for g in range(2, p) if len({pow(g, j, p) for j in range(n)}) == n)
        witnesses = [3 * pow(h, j, p) % p for j in range(n)]
        even = [x for x in witnesses if x % 2 == 0]
        assert len(even) == n//2 and all(x % 2 == 0 for x in even)
        roots = [exp(1j*tau*x/p) for x in range(p)]
        assert abs(sum(roots[(p//2)*x % p] for x in even)) > len(even)/2
        stats["biased sets"] += 1
        for index in range(1, n+1):
            if n % index:
                continue
            size = n//index
            c = index-1
            local = range(0, size, 2)
            small = fourier(local, size)
            large = fourier([c+index*k for k in local], n)
            for j, value in enumerate(large):
                lifted = exp(-1j*tau*c*j/n) * small[j % size]/index
                worst = max(worst, abs(value-lifted))
                stats["lifted modes"] += 1
            stats["indices"] += 1
        for a, b in ((1, 2), (2, 5), (4, 9), (2, 2)):
            first = [pow(x, a, p) for x in witnesses]
            second = [pow(x, b, p) for x in witnesses]
            for u, v in ((1, 0), (0, 1), (1, 1)):
                values = [roots[(u*x+v*y) % p] for x, y in zip(first, second)]
                # Average the untwisted sums for a fixed quotient of two inputs.
                sums = []
                for d in range(n):
                    ca = u * (pow(h, a*d, p) - 1)
                    cb = v * (pow(h, b*d, p) - 1)
                    sums.append(sum(roots[(ca*x+cb*y) % p]
                                    for x, y in zip(first, second)) / n)
                kernel = gcd(n, a*u, b*v)
                for freq in (0, 1, 2):
                    chi = [exp(1j*tau*freq*j/n) for j in range(n)]
                    direct = sum(c*z for c, z in zip(chi, values))/n
                    square = sum(c*s for c, s in zip(chi, sums))/n
                    rotated = sum(c*z for c, z in zip(chi, values[1:]+values[:1]))/n
                    worst = max(worst, abs(square-abs(direct)**2),
                                abs(chi[1]*rotated-direct))
                    if freq % kernel:
                        worst = max(worst, abs(direct))
                        stats["zero fibers"] += 1
                    stats["twists"] += 1
    assert worst < 1e-10
    print("Cyclic parameter checks", dict(stats), "max numerical error", worst)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    constants()
    exponent_controls()
    dense_graph_controls()
    orbit_controls()
    reduced_field(73, 73)
    reduced_field(343, 7)
    parameter_controls()
