"""Direct projective, elliptic and Frobenius checks of the hidden-shift cover."""

from collections import Counter, defaultdict
from itertools import combinations
from math import gcd, prod

import numpy as np

from cubic_period import monic_gcd
from inert_cube_check import add, shift
from inert_shift import image, rotate, verify, witness
from root_adaptive_norm import multiply
from structure import primes_through


def projective():
    counts = Counter()
    work = Counter()
    for p in primes_through(257)[2:]:
        images = defaultdict(Counter)
        for j in range(3):
            for x in [None, *range(p)]:
                a, b = image(x, j, p)
                assert a % p or b % p
                if b % p:
                    r = pow(a*pow(b, -1, p), 3, p)
                    if r not in (0, 1):
                        images[r][j] += 1
                        counts["infinity"] += x is None
        for j in range(3):
            assert 3*sum(bool(images[r][j]) for r in range(2, p)) <= p-2
        for r in range(2, p):
            counts["arguments"] += 1
            assert all(count % 3 == 0 for count in images[r].values())
            if p % 3 == 1:
                assert not images[r] or pow(r, (p-1)//3, p) == 1
                continue
            u = pow(r, (2*p-1)//3, p)
            if p % 9 == 8:
                assert sorted(images[r].values()) in ([], [3, 3, 3])
                continue
            label = shift(p, pow(u, -1, p))
            j, x = witness(r, p, work)
            assert images[r] == {(1-label) % 3: 3} and j == (1-label) % 3
            assert verify(x, j, r, p)
            counts["prime witnesses"] += 1
    print("projective", dict(counts))


def planted():
    counts = Counter()
    for p in primes_through(127)[2:]:
        square = defaultdict(list)
        for y in range(p):
            square[y*y % p].append(y)
        seen = {}
        sizes = Counter()
        shifts = Counter()
        for t in range(1, p):
            c = (t**3-1)*pow(2, -1, p) % p
            if not c:
                continue
            if c not in seen:
                points = [(x, y) for x in range(p) for y in square[(x**3+c*c) % p]]
                seen[c] = {add(p, q, add(p, q, q)) for q in points}
            point = (t, (1+c) % p)
            allowed = [j for j, delta in enumerate((None, (0, c), (0, p-c)))
                       if add(p, point, delta) in seen[c]]
            shifts.update(allowed)
            sizes[len(allowed)] += 1
            if p % 9 in (2, 5):
                assert allowed == [shift(p, t)]
            if p % 3 == 1 and pow(2*c, (p-1)//3, p) != 1:
                assert allowed == [0]
                counts["split forced zero"] += 1
        if p % 9 == 1:
            fermat = sum((i**3+j**3-1) % p == 0 for i in range(1, p) for j in range(1, p))
            assert sizes[3] == fermat//9-2 and sizes[1] == p-4-fermat//3
            assert sum(shifts.values()) == p-10
            print("split exception p, Fermat pairs, histogram", p, fermat, dict(sizes))
        elif p % 9 == 8:
            assert sizes[3] == (p-8)//3 and sizes[0]+sizes[3] == p-2
        else:
            assert sizes == {1: p-(4 if p % 3 == 1 else 2)}
        if p % 3 == 2:
            assert 3*max(shifts.values(), default=0) <= p-2
        counts["arguments"] += sum(sizes.values())
        counts["shift incidences"] += sum(shifts.values())
    print("planted", dict(counts))


def degrees_and_orientation(r, j, p):
    """Build the homogeneous nonic, dehomogenize and use independent polynomial gcds."""
    a, b = [-1, -3, 0, 1], [0, 3, 3, 0]
    for _ in range(j):
        a, b = [-x-y for x, y in zip(a, b)], a
    left = multiply(a, multiply(a, a))
    right = multiply(b, multiply(b, b))
    f = [(x-r*y) % p for x, y in zip(left, right)]
    infinity = not f[-1]
    if infinity:
        f.pop()
    assert f[-1]
    d = len(f)-1
    f = [x*pow(f[-1], -1, p) % p for x in f]

    def reduce(poly):
        work = poly[:]
        while len(work) > d:
            scale = work.pop() % p
            if scale:
                start = len(work)-d
                for i in range(d):
                    work[start+i] -= scale*f[i]
        return [x % p for x in work]+[0]*(d-len(work))

    x = [0, 1]+[0]*(d-2)
    value = x
    degrees = Counter()
    orientation = []
    for i in range(1, 7):
        base = value
        for bit in bin(p)[3:]:
            value = reduce(multiply(value, value))
            if bit == "1":
                value = reduce(multiply(value, base))
        difference = np.array(value)-np.array(x)
        fixed = len(monic_gcd(np.array(f), difference, p))-1
        new = fixed-sum(e*count for e, count in degrees.items() if i % e == 0)
        assert new >= 0 and new % i == 0
        if new:
            degrees[i] = new//i
        if i == 2:
            for k in range(3):
                u, v = zip(rotate(0, 1, k), rotate(1, 0, k))
                product = reduce(multiply(value, list(v)))
                if product == reduce(list(u)):
                    orientation.append(k)
    assert sum(i*c for i, c in degrees.items()) == d and len(orientation) == 1
    degrees[1] += infinity
    return tuple(sorted(degrees.elements())), orientation[0], infinity


def frobenius():
    counts = Counter()
    for p in primes_through(47):
        if p % 9 not in (2, 5) or p < 5:
            continue
        for r in (2, 3, p-1):
            u = pow(r, (2*p-1)//3, p)
            s = shift(p, pow(u, -1, p))
            for j in range(3):
                pattern, orientation, infinity = degrees_and_orientation(r, j, p)
                assert orientation == (p+1)//3*(1-s-j) % 3
                assert pattern == ((1, 1, 1, 2, 2, 2) if not orientation else (3, 6))
                counts[pattern] += 1
                counts["infinity"] += infinity
    print("Frobenius", dict(counts))


def charts(n):
    """Projective points over Z/n. Normalize the second coordinate to gcd(y,n)."""
    for y in range(1, n+1):
        if n % y:
            continue
        seen = set()
        for x in range(n):
            if gcd(x, y) != 1 or x in seen:
                continue
            yield x, y
            seen.update(x*u % n for u in range(1, n, n//y) if gcd(u, n) == 1)


def literal_counts(n):
    out = Counter()
    for x, y in charts(n):
        a = x**3-3*x*y*y-y**3
        b = 3*x*y*(x+y)
        for j in range(3):
            u, v = rotate(a, b, j)
            if gcd(v, n) == 1:
                out[j, pow(u*pow(v, -1, n), 3, n)] += 1
    return out


def composite():
    primes = primes_through(19)[2:]
    singles = {p: literal_counts(p) for p in primes}
    counts = Counter()
    cases = [(p*q, p, q) for p, q in combinations(primes, 2)]
    for n, p, q in [*cases, (275, 5, 11)]:
        values = literal_counts(n)
        assert sum(1 for _ in charts(n)) == (p+1)*(q+1)*(n//(p*q))
        passing = 0
        for r in range(2, n):
            if gcd(r*(r-1), n) != 1:
                continue
            total = 0
            for j in range(3):
                expected = prod(singles[v][j, r % v] for v in (p, q))
                assert values[j, r] == expected and expected % 9 == 0
                total += expected
            passing += total > 0
            counts["regular"] += 1
        assert 3*(passing+2) <= n
        counts["soluble"] += passing
        counts["moduli"] += 1
    print("projective CRT", dict(counts))


if __name__ == "__main__":
    projective()
    planted()
    frobenius()
    composite()
