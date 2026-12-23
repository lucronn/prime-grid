"""Check support symmetries and higher-degree maps of the signed cubic."""

from collections import Counter
from itertools import combinations, product
from math import gcd, isqrt

from flint import ctx, fmpz


def compose(left, right):
    a, b, c, d = left
    e, f, g, h = right
    return a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h


def dihedral():
    current = (1, 0, 0, 1)
    for _ in range(4):
        yield current
        yield compose(current, (-1, 0, 0, 1))
        current = compose((1, -1, 1, 1), current)


GROUP = tuple(dihedral())


def normalize(matrix, n):
    first = next(value for value in matrix if value % n)
    scale = pow(first, -1, n)
    return tuple(scale*value % n for value in matrix)


def projective_test():
    total = 0
    for p in range(5, 44):
        if not fmpz(p).is_prime():
            continue
        survivors = set()
        checked = 0
        # Scalar normalization fixes the bottom row to (0,1) or (1,d).
        for c, d in [(0, 1), *((1, j) for j in range(p))]:
            for a, b in product(range(p), repeat=2):
                if (a*d-b*c) % p == 0:
                    continue
                checked += 1
                if c and a not in (0, 1, p-1):
                    continue
                for x in (-1, 0, 1):
                    u, v = (a*x+b) % p, (c*x+d) % p
                    if u*v*(u-v)*(u+v) % p:
                        break
                else:
                    survivors.add(normalize((a, b, c, d), p))
        assert checked == p*(p*p-1)
        assert len(survivors) == 8
        assert survivors == {normalize(g, p) for g in GROUP}
        total += checked
    print("Projective permutations checked", total)


def crt_test(q, r):
    """Exhaust the projective lifts modulo q² and all independent r components."""
    n = q*q*r
    scale = q*q*pow(q*q, -1, r)
    outcomes = Counter()
    for left, right in product(GROUP, repeat=2):
        base = normalize(left, q)
        fixed = base.index(1)
        for digits in product(range(q), repeat=3):
            offsets = list(digits)
            offsets.insert(fixed, 0)
            lift = tuple(x+q*y for x, y in zip(base, offsets))
            mixed = tuple((x+(y-x)*scale) % n for x, y in zip(lift, right))
            minors = [mixed[i]*left[j]-mixed[j]*left[i]
                      for i, j in combinations(range(4), 2)]
            factor = gcd(n, *minors)
            assert factor == n or 1 < factor < n
            outcomes[factor == n] += 1
    assert outcomes == {True: 8, False: 64*q**3-8}
    print("Modulus", n, "global maps", outcomes[True], "factor recoveries", outcomes[False])


def signs(n, coefficient=-1):
    return [int(fmpz(x*x*x+coefficient*x).jacobi(n)) for x in range(n)]


def twist_test():
    counts = Counter()
    for n in range(17, 2048, 24):
        weights = signs(n, 1)
        roots = {x for x in range(n) if (x*x-1) % n == 0}
        assert sum(weights) % 4 == sum(signs(n)) % 4 == len(roots) % 4
        assert {1, n-1} <= roots
        for x in roots - {1, n-1}:
            assert 1 < gcd(x-1, n) < n
        counts[len(roots)] += 1

    # A mixed action on two split components swaps the hidden pairs.
    n = 17*73
    u = (2*73*pow(73, -1, 17)-1) % n
    weights = signs(n, 1)
    assert all(weights[x] == weights[u*x % n] for x in range(n))
    assert u*u % n == 1 and gcd(u-1, n) == 17
    print("Twisted root counts", sorted(counts.items()), "mixed multiplier", u)


def tripling(x, p, coefficient):
    t = x*x % p
    ratio = (t*t-6*coefficient*t-3)*pow(3*t*t+6*coefficient*t-1, -1, p) % p
    return x*ratio*ratio % p


def orbit_test():
    counts = Counter()
    checked = 0
    for n in range(17, 2048, 24):
        weights = signs(n)
        remaining = {x for x in range(n) if weights[x]}
        roots = {x for x in range(n) if (x*x+1) % n == 0}
        exceptional = set()
        while remaining:
            x = next(iter(remaining))
            orbit = {(a*x+b)*pow(c*x+d, -1, n) % n for a, b, c, d in GROUP}
            assert orbit <= remaining and all(weights[t] == weights[x] for t in orbit)
            assert len(orbit) in (2, 4, 8)
            if len(orbit) == 2:
                exceptional |= orbit
            if len(orbit) == 4:
                assert all(((t-1)**2-2) % n == 0 or ((t+1)**2-2) % n == 0
                           for t in orbit)
            counts[len(orbit)] += 1
            remaining.difference_update(orbit)
        assert exceptional == roots and sum(weights) % 4 == len(roots) % 4
        checked += 1
    print("Moduli", checked, "orbits by size", sorted(counts.items()))


def nonlinear_test():
    tested = tripled = unsigned = changes = 0
    for p in range(17, 4096, 24):
        if not fmpz(p).is_prime():
            continue
        weights = signs(p)
        support = {x for x in range(p) if weights[x]}
        roots = {x for x in support if (x*x+1) % p == 0}
        for coefficient in (-1, 1):
            local = weights if coefficient == -1 else signs(p, coefficient)
            domain = {x for x in range(p) if local[x]}
            images = set()
            for x in domain:
                y = tripling(x, p, coefficient)
                assert local[y] == local[x]
                if (x*x-coefficient) % p == 0:
                    assert y == x
                images.add(y)
            assert images == domain
            tripled += len(images)
        tested += 1
        if gcd(5, p*p-1) == 1:
            image = {x: (x**5-5*x**3+5*x) % p for x in support}
            assert set(image.values()) == support
            differences = sum(weights[x] != weights[y] for x, y in image.items())
            assert differences and all(image[x] not in roots for x in roots)
            assert all(image[x]*pow(11, -1, p) % p == x for x in roots)
            if p == 17:
                assert image[4] == 10
            unsigned += 1
            changes += differences
        # A representative of height <= sqrt(p/2) cannot give either root.
        h = isqrt(p//2)
        for root in roots:
            assert all(min(root*v % p, -root*v % p) > h for v in range(1, h+1))
    print("Tripling primes and supported inputs", tested, tripled)
    print("Dickson permutation primes and sign changes", unsigned, changes)


if __name__ == "__main__":
    ctx.threads = 1
    projective_test()
    crt_test(5, 17)
    crt_test(7, 17)
    orbit_test()
    twist_test()
    nonlinear_test()
