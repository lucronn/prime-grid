"""Compare the orbit recurrence and the single exceptional label with integer words."""

from collections import Counter
from math import gcd, isqrt

from quadratic_line_radius_strip_singular_grid_cmfivebranch import START, step
from quadratic_line_radius_strip_singular_grid_cmspintheta import reduced
from quadratic_line_radius_strip_singular_grid_cmspinwalk import (
    IDENTITY, inverse, letters, linear, multiply, project,
)


def sign(p, a):
    return 1 if pow(a, (p-1)//2, p) == 1 else -1


def image(permutation, support):
    return {permutation[x] for x in support}


def graph(p, levels, stats):
    u, v, e, f, pi = letters(p)
    axis = multiply(p, u, v)
    alpha = linear(p, (1, pi), (-1, IDENTITY), (-2, e))
    zeta = multiply(p, e, inverse(p, alpha))
    assert multiply(p, alpha, alpha) == linear(p, (-2, IDENTITY))

    def action(matrix):
        back = inverse(p, matrix)
        return lambda x: project(p, multiply(p, multiply(p, matrix, x), back))

    conjugate = action(pi)

    def pure(node):
        a, b, x = node
        spin = linear(p, (2*x, IDENTITY), (2*a+b, u), (2*a-b, v))
        return conjugate(multiply(p, spin, axis))

    points = [pure(START)]
    index = {points[0]: 0}
    permutations = [[] for _ in range(5)]
    actions = [action(g) for g in (e, f, zeta, alpha, pi)]
    for point in points:
        for perm, transform in zip(permutations, actions):
            target = transform(point)
            if target not in index:
                index[target] = len(points)
                points.append(target)
            perm.append(index[target])
    left, right, z, reversal, reflect = permutations
    size = len(points)
    epsilon = sign(p, -10)
    assert size == p*(p+epsilon)//2 and reflect[0] == 0
    fixed_z = sum(x == i for i, x in enumerate(z))
    fixed_j = sum(x == i for i, x in enumerate(reflect))
    assert fixed_z == (sign(p, 30) == 1) and fixed_j == 1+(p-epsilon)//2
    cycles = []
    labels = {}
    for i in range(size):
        if i in labels:
            continue
        orbit = {i, z[i], z[z[i]]}
        other = image(reflect, orbit)
        label = None if other == orbit else len(cycles)
        for x in orbit | other:
            labels[x] = label
        if label is not None:
            cycles.append((orbit, orbit | other))
    assert 6*len(cycles) == size+2*fixed_z-3*fixed_j

    rows = []
    for orbit, _ in cycles:
        hits = Counter(labels[reversal[x]] for x in orbit)
        rows.append({j for j, count in hits.items() if j is not None and count % 2})
    assert all(i in rows[j] for i, row in enumerate(rows) for j in row)

    support = {0}
    for length, nodes in enumerate(levels):
        direct = set()
        for node in nodes:
            direct.symmetric_difference_update((index[pure(node)],))
        assert direct == support
        stats["state comparisons"] += size
        next_support = image(left, support) ^ image(right, support)
        backwards = image(reversal, support)
        correction = backwards ^ image(z, backwards) ^ image(z, image(z, backwards))
        assert next_support == backwards ^ correction
        if length == 1:
            compressed = {i for i, (orbit, _) in enumerate(cycles) if orbit & correction}
        if length:
            expanded = set().union(*(cycles[i][1] for i in compressed))
            assert expanded == correction
            stats["projection needed"] += bool(expanded)
            compressed = {i for i, row in enumerate(rows) if len(row & compressed) % 2}
        support = next_support
    print("Prime, shell, compressed dimension", p, size, len(rows))


def order(p):
    # Principal powers from a compatible odd root in the binary lattice.
    b = 1
    for j in range(1, 26):
        if (b*b+p) % (4 << j):
            b += 1 << j
        assert (b*b+p) % (4 << j) == 0
        if reduced(1 << j, b, (b*b+p)//(4 << j))[0][0] == 1:
            return j
    return None


def exceptional(p, d, n):
    if d is None or n % d:
        return None
    limit = 4 << d
    candidates = []
    for v in range(1, isqrt(limit//p)+1, 2):
        square = limit-p*v*v
        t = isqrt(square)
        if t*t == square:
            candidates.append(t)
    t, = candidates
    prev, cur = 2, t
    for _ in range(1, n//d):
        prev, cur = cur, t*cur-(prev << d)
    return cur if cur % 4 == 1 else -cur


def arithmetic(primes, levels, stats):
    for p in primes:
        d = order(p) if p % 8 == 7 else None
        for k, nodes in enumerate(levels):
            n = 2*k+1
            power = 4 << n
            differing = set()
            for u, v, z in nodes:
                if (gcd(u, v) % p == 0) != ((power-z*z) % p == 0):
                    differing.symmetric_difference_update((z,))
            special = exceptional(p, d, n)
            expected = {special} if special is not None and sign(p, -10) == 1 else set()
            assert differing == expected
            stats["event polynomials"] += 1
            stats["exceptional labels"] += len(differing)
            stats["ignoring five"] += special is not None and not differing
            stats["prime-only misses"] += any(power-z*z != p for z in differing)
            for z in differing:
                t = isqrt((power-z*z)//p)
                assert p*t*t+z*z == power
                if n > d:
                    assert (z-1) % (1 << max(d+1, 3)) != 0
                    stats["proper powers of the ideal"] += 1


if __name__ == "__main__":
    height = 332981293
    assert height == 43*7743751 and all(height % i for i in range(2, 43))
    words = [[START]]
    for _ in range(12):
        words.append([step(node, d) for node in words[-1] for d in (1, -1)])
    for tests, extra in (((7, 17, 23, 31), ()), ((41, 47), (71, 73, 89, 103))):
        totals = Counter()
        for prime in tests:
            graph(prime, words, totals)
        arithmetic(tests+extra, words, totals)
        print(dict(totals))
