"""Independent reduced checks for the final 11 transition in a proof trajectory."""

from collections import Counter, defaultdict
from itertools import combinations, product
from math import gcd, isqrt, sqrt

import numpy as np

from gfn_discovery_prefix_digits import dense_graph_controls, prefixes
from gfn_discovery_prefix_ends import binary_states
from gfn_discovery_prefix_triples import trial_prime


EPS_BITS = 420_000
TOL = 1e-10


def constants():
    gap = 65_536
    least = 165_000_000
    half = 166_000_000
    pair_index = 66_050
    spectrum = 132_100
    assert 1 + 500 + gap < pair_index and 2 * pair_index <= spectrum
    assert half - 501 - gap // 2 > least
    assert half - least > EPS_BITS
    rho = 2 * EPS_BITS + 1
    k = 16 + 4 * spectrum + 14 * rho
    popular = 3 + 2 * k + rho
    difference = 2 + k + 2 * popular
    upper = 2 + k + 2 * difference + popular
    lower = least - rho - 6
    assert upper == 21 + 13 * k + 5 * rho < lower
    assert rho + 6 < least
    print("K, dilation, growth and slack in log2", k, upper, lower, lower - upper)
    # A difference fiber costs sqrt(1/p + p eps²/N) plus eps.
    for index, bits in ((pair_index, 96_743), (503, 104_900)):
        assert 332_000_000 > 2 * EPS_BITS
        penalty = (index + 2) // 2 + 1
        assert EPS_BITS - penalty >= 4 * bits
        print("Index ceiling, triple bias exponent", index, bits)
    for bits, windows in ((95_000, 6), (3_300, 3_300)):
        margin = 96_743 - bits - 3 - 28 * (3 + windows)
        assert margin > 0
        print("Prescribed bits, windows, relative margin", bits, windows, margin)
    for bits, windows, margin in ((100_000, 6, 4645), (3_500, 3500, 3313)):
        assert 104_900 - bits - 3 - 28 * (3 + windows) == margin
        print("Consecutive bits, windows, relative margin", bits, windows, margin)


def check_exponents():
    checked = 0
    for h in range(3, 1024, 2):
        powers = prefixes(h)
        for i, j, k in combinations(range(len(powers)), 3):
            if not powers[j] % (1 << (j-i)) or not powers[k] % (1 << (k-j)):
                continue
            for s in (1, 4, 9):
                u = h << s
                for left, right in combinations((i, j, k), 2):
                    a, b = powers[left], powers[right]
                    assert gcd(a, b, u) < 1 << (right-left)
                    assert gcd(a, u)**2 < u and gcd(b, u)**2 < u
                    assert gcd(b-a, u)**2 < u << (right-left)
                checked += 1
    print("Strict exponent triples with both appended strings nonzero", checked)


def check_tagged_expansion():
    """Exhaust all A in Z/7Z and both scalars. Compute tag counts arithmetically."""
    p = 7
    counts = Counter()
    for mask in range(1, 1 << p):
        a = {i for i in range(p) if mask >> i & 1}
        subsets = [set(c) for n in range(1, len(a)+1) for c in combinations(a, n)]

        def add(x, y):
            return {(i+j) % p for i in x for j in y}

        def scale(x, r):
            return {r*i % p for i in x}

        neg = scale(a, -1)
        diff = len(add(a, neg))
        for r, s in product(range(p), repeat=2):
            b, c = scale(a, -r), scale(a, -s)
            n, m = len(add(a, c)), len(add(a, b))

            def growth(x):
                return n * len(add(x, b)) + m * len(add(x, c))

            # Comparing ratios by cross multiplication also checks minimizer ties.
            y = subsets[0]
            for x in subsets:
                if growth(x)*len(y) < growth(y)*len(x):
                    y = x
            g = growth(y)
            assert g*len(a) <= 2*n*m*len(y)
            both = len(add(add(y, b), c))
            assert n*m*both*len(y) <= g**2
            extended = add(y, neg)
            assert growth(extended)*len(y) <= g*len(extended)
            assert m*len(add(extended, c))*len(y) <= g*diff
            assert n*len(add(y, b)) <= g
            for sign in (-1, 1):
                expanded = add(add(a, b), scale(c, sign))
                assert add(a, scale(a, -(r+sign*s))) <= expanded
                if sign == 1:
                    assert len(expanded)*len(y) <= diff*both
                else:
                    assert len(expanded)*len(y) <= len(add(extended, c))*len(add(y, b))
                assert len(expanded)*len(a)**2 <= 4*diff*n*m
                counts[sign] += 1
            counts["proper minimizer"] += len(y) != len(a)
            counts["unequal tags"] += n != m
    assert counts["proper minimizer"] and counts["unequal tags"]
    print("Tagged sum and difference checks", dict(counts))


def check_pivot(p, group, subset, counts):
    """Check the small generating set of translations and count the collision terms."""
    g = set(subset)
    differences = Counter(((a-c) % p, (b-d) % p) for (a, b), (c, d) in product(g, repeat=2))
    units = {(c, d): (pow(c, -1, p), pow(d, -1, p)) for c, d in differences if c and d}
    if not units:
        counts["no unit"] += 1
        return
    ratios = {(a*x % p, b*y % p) for a, b in differences for x, y in units.values()}
    translations = g | {(1, 1)}
    outside = {}
    for x, y in translations:
        for a, b in ratios:
            pivot = ((a+x) % p, (b+y) % p)
            if pivot not in ratios:
                outside[x, y] = pivot
                break
    if all(x == y for x, y in g):
        assert all(x == y for x, y in ratios) and len(ratios) < p*p
        assert outside or len(ratios) == p
        counts["diagonal"] += 1
        return
    assert bool(outside) == (len(ratios) < p*p)
    counts["one insufficient"] += bool(outside) and (1, 1) not in outside
    counts["proper" if outside else "full"] += 1
    choices = set(outside.values()) if outside else ratios
    f = min(len({point[i] for point in group}) for i in (0, 1))
    total_unit = 0
    for a, b in choices:
        sums = Counter(((x-a*u) % p, (y-b*v) % p) for (x, y), (u, v) in product(g, repeat=2))
        unit = other = 0
        for (c, d), mult in differences.items():
            matches = mult * differences[a*c % p, b*d % p]
            if c and d:
                unit += matches
            else:
                other += matches
        assert not outside or not unit
        assert other*f <= 2*len(g)**2*len(group)
        assert unit+other == sum(count**2 for count in sums.values())
        assert len(sums)*(unit+other) >= len(g)**4
        total_unit += unit
    assert total_unit <= len(g)**4


def pivot_controls():
    counts = Counter()
    for p in (7, 11, 13, 17, 19):
        for e in (1, 2, 3, 5):
            group = {(x, pow(x, e, p)) for x in range(1, p)}
            for n in (3, 4, 6):
                check_pivot(p, group, sorted(group)[:n], counts)
    p = 7
    group = set(product(range(1, p), repeat=2))
    check_pivot(p, group, [(x, 2*x % p) for x in range(1, p)], counts)
    full = set(product((1, 2), repeat=2))
    check_pivot(3, full, full, counts)
    assert min(counts["diagonal"], counts["full"], counts["proper"], counts["one insufficient"]) > 0
    print("Pivot controls", dict(counts))


def fibers(p, vertices, counts):
    """Both projected coordinates are active. The third frequency can vanish."""
    size = len(vertices)
    density = np.zeros((p, p, p))
    for v in vertices:
        density[v] += 1/size
    spectrum = np.fft.fftn(density)
    bias = np.abs(spectrum[:, :, 0])
    bias[0, 0] = 0
    epsilon = bias.max()
    nu = Counter(((a-d) % p, (b-e) % p, (c-f) % p)
                 for (a, b, c), (d, e, f) in product(vertices, repeat=2))
    projection = Counter()
    by_z = defaultdict(Counter)
    for (x, y, z), weight in nu.items():
        projection[x, y] += weight
        by_z[z][x, y] += weight
    mass = size**2
    n = len({(x, y) for x, y, _ in vertices})
    energy = sum(v*v for v in projection.values())/mass**2
    assert abs(energy - (1+(bias**4).sum())/p**2) < TOL
    assert abs(1/n - (1+(bias**2).sum())/p**2) < TOL
    assert energy <= 1/p**2 + epsilon**2/n + TOL
    counts["zero mode necessary"] += energy > (bias**4).sum()/p**2 + TOL
    peak = sum(max(row.values()) for row in by_z.values())/mass
    assert peak <= sqrt(p*energy) + TOL
    # For each fiber check the stronger weighted Gram bound directly.
    diagonal = sum(sum(t*t for t in row.values())/sum(row.values()) for row in by_z.values())/mass
    assert diagonal <= peak + TOL
    first = np.arange(p)[:, None, None]
    second = np.arange(p)[None, :, None]
    third = np.arange(p)[None, None, :]
    averaged = np.zeros_like(spectrum)
    for (a, b, c), weight in nu.items():
        averaged += weight*spectrum[a*first % p, b*second % p, c*third % p]/mass
    target = np.abs(spectrum)**2
    residual = np.max(np.abs(averaged-target))
    assert residual < TOL
    # The projected characters have a Gram matrix indexed by projected differences.
    grid = np.arange(1, p)
    for row in by_z.values():
        total = sum(row.values())
        exact = np.zeros((p-1, p-1), dtype=complex)
        for ((x, y), u), ((v, w), t) in product(row.items(), repeat=2):
            exact += u*t*spectrum[(x-v)*grid[:, None] % p, (y-w)*grid % p, 0]
        diag = sum(t*t for t in row.values())
        assert np.max(abs(exact.imag)) < TOL
        assert exact.real.max() <= diag + epsilon*(total**2-diag) + TOL
        counts["diagonal necessary"] += exact.real.max() > epsilon*total**2 + TOL
    active = target[1:, 1:, :]
    assert (active**2).max() <= diagonal + epsilon*(1-diagonal) + TOL
    counts["nontrivial Gram bounds"] += diagonal + epsilon*(1-diagonal) < 1-TOL
    counts["frequencies"] += active.size
    counts["all triples"] += spectrum.size
    counts["panels"] += 1


def small_groups():
    counts = Counter()
    for p in (5, 7, 11, 13, 17):
        trial_prime(p)
        for m in range(1, p):
            if (p-1) % m:
                continue
            group = {pow(x, m, p) for x in range(1, p)}
            for a in range(1, len(group)+1):
                vertices = [(pow(x, a, p), pow(x, 2*a+1, p), pow(x, 4*a+3, p)) for x in group]
                assert len(set(vertices)) == len(group)
                fibers(p, vertices, counts)
    assert counts["diagonal necessary"] and counts["nontrivial Gram bounds"]
    assert counts["all triples"] == 242_768 and counts["frequencies"] == 210_712
    print("Difference and Fourier checks", {k: int(v) for k, v in counts.items()})


def small_primes():
    panels = [(73, 73), (343, 7)]
    for q in range(3, 200, 2):
        p = 4*q*q+1
        if any(n % i == 0 for n in (q, p) for i in range(2, isqrt(n)+1)):
            continue
        if (q, q) not in panels and any(x % 4 == 3 for x in prefixes(q)[2:]):
            panels.append((q, q))
    results = []
    for d, q in panels:
        p = (2*d)**2+1
        trial_prime(q)
        trial_prime(p)
        h = d*d//q
        n = 2*h
        generator = next(pow(g, 2*q, p) for g in range(2, p)
                         if all(pow(g, 2*q*(n//r), p) != 1 for r in (2, q)))
        witnesses = [3]
        for _ in range(n-1):
            witnesses.append(witnesses[-1]*generator % p)
        assert len(set(witnesses)) == n
        shifts = [j for j in range(h.bit_length()-1, 0, -1) if (h >> j) % 4 == 3 and h >> (j+2)]
        endpoint = pow(3, n, p)
        for j in shifts:
            e = h >> (j+2)
            cells = [set() for _ in range(3)]
            for w in witnesses:
                states, end = binary_states(w, h, (j+2, j+1, j), p)
                assert states == tuple(pow(w, r, p) for r in (e, 2*e+1, 4*e+3))
                assert end**2 % p == endpoint
                for b, seen in enumerate(cells, 1):
                    seen.add(tuple(x % (1 << b) for x in states))
            print("p, witnesses, last shift, occupied of 8,64,512", p, n, j, *map(len, cells))
            results.append((p, j, *map(len, cells)))
        if not shifts:
            print("p, witnesses, no strict 11 triple", p, n)
    assert results == [
        (470597, 7, 8, 64, 512), (470597, 1, 8, 64, 512),
        (8837, 2, 8, 46, 84), (8837, 1, 8, 48, 86),
        (42437, 1, 8, 60, 166), (98597, 3, 8, 64, 240), (98597, 2, 8, 64, 232),
    ]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the growth and witness checks")
    constants()
    check_exponents()
    dense_graph_controls()
    check_tagged_expansion()
    pivot_controls()
    small_groups()
    small_primes()
