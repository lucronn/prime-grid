"""Literal group images, independent polynomial cubes and local elliptic descent checks."""

from collections import Counter, defaultdict
from functools import cache
from itertools import product
from math import gcd, prod

from cubic_resolvent import global_code, jacobi, norm
from inert_cube import (OMEGA, ONE, conjugate, correction, cube, inverse,
                        multiply, passes, propose)
from signed_root import factors
from structure import primes_through


def add(p, left, right):
    if left is None:
        return right
    if right is None:
        return left
    x, y = left
    u, v = right
    if x != u:
        slope = (v-y)*pow(u-x, -1, p) % p
    elif (v+y) % p == 0:
        return None
    else:
        slope = 3*x*x*pow(2*y, -1, p) % p
    a = (slope**2-x-u) % p
    return a, (slope*(x-a)-y) % p


@cache
def shift(p, t):
    # (1-omega)(t-omega^2) in the integral basis.
    label = jacobi((t+2, 1-t), p)
    return label*pow((p+1)//3, -1, 3) % 3


def elliptic():
    counts = Counter()
    for p in primes_through(61)[2:]:
        square = defaultdict(list)
        for y in range(p):
            square[y*y % p].append(y)
        sums = [0]*3
        size = 0
        for c in range(1, p):
            points = [None]+[(x, y) for x in range(p) for y in square[(x**3+c*c) % p]]
            shifts = (None, (0, c), (0, p-c))
            image = {add(p, q, add(p, q, q)) for q in points}
            assert 3*len(image) <= len(points) and set(shifts) <= set(points)
            counts["curves"] += 1
            if p % 3 == 2:
                assert len(points) == p+1
            for t, y in points[1:]:
                if not t:
                    continue
                size += 1
                w = (y-c) % p
                assert w and (t**3*pow(w, -1, p)-w-2*c) % p == 0
                assert (w*2+2*c-2*y) % p == 0
                ok = [j for j, q in enumerate(shifts) if add(p, (t, y), q) in image]
                counts["shift count "+str(len(ok))] += 1
                for j in ok:
                    sums[j] += 1
                if p % 9 in (2, 5):
                    u = pow(w, pow(3, -1, p-1), p)
                    normalized = t*pow(u, -2, p) % p
                    assert ok == [shift(p, normalized)]
                    counts["inert shifts"] += 1
                    counts["planted"] += w == 1
        assert size == (p-1)*(p-2)
        assert 3*max(sums) <= (p-1)*(p+1)
        counts["points"] += size
    print("elliptic", dict(counts))


def polynomial(x, y, n):
    return (x**3-3*x*y*y+y**3) % n, 3*x*y*(x-y) % n


def pencils():
    counts = Counter()
    for p in primes_through(61)[2:]:
        values = set()
        for x, y in product(range(p), repeat=2):
            a, b = polynomial(x, y, p)
            assert (a, b) == cube((x, y), p)
            assert (a-2*b-(x**3-6*x*x*y+3*x*y*y+y**3)) % p == 0
            if (a-2*b) % p == 1:
                values.add(b)
        cubes = {pow(x, 3, p) for x in range(p)}
        for t in range(p):
            size = norm((1+2*t, t))
            assert size == (t+1)**3-t**3
            if size % p == 0:
                continue
            assert t not in values or size % p in cubes
            counts["regular"] += 1
            counts["norm only"] += size % p in cubes and t not in values
            counts["full"] += t in values
    print("pencil", dict(counts))


def audit(n, counts):
    fs = factors(n)
    units = [(x, y) for x, y in product(range(n), repeat=2) if gcd(x*x-x*y+y*y, n) == 1]
    full = {polynomial(x, y, n) for x, y in units}
    torus = {multiply(x, inverse(conjugate(x, n), n), n) for x in full}
    rank = sum(2 if q % 3 == 1 else 1 for q, _ in fs)
    phi = prod((q-1)*q**(e-1) for q, e in fs)
    assert len(full)*3**rank == len(units)
    assert len(torus)*phi*3**len(fs) == len(units)
    accepted = Counter()
    work = Counter()
    prime = fs == [(n, 1)]
    pivot = (n*n-1)//3 % 3
    assert pivot and jacobi(OMEGA, n) == pivot
    for x in units:
        code = jacobi(x, n)
        assert code is not None
        if x[1] == 1:
            assert code == global_code(x, fs)
            counts["local labels"] += 1
        for projected, images in ((False, full), (True, torus)):
            arg, root = propose(x, n, projected, work)
            s = -code*(2 if projected else 1)*pow(pivot, -1, 3) % 3
            target = multiply(arg, (ONE, OMEGA, (n-1, n-1))[s], n)
            exists = target in images
            actual = correction(root, arg, n)
            if actual is not None:
                assert actual == s and exists
            if prime:
                assert exists and actual is not None
            accepted[projected] += exists
            counts["projected" if projected else "full"] += exists
            counts["proposal misses on composites"] += exists and actual is None
            if prime and not projected:
                m = (n+1)//3
                sign = 1 if m % 3 == 2 else -1
                e = (1+sign*m*(n-1))//3
                assert e % ((n*n-1)//3) == pow(3, -1, (n*n-1)//3)
                assert pow(norm(root), 3, n) == norm(x) % n
    assert accepted[False]*3**(rank-1) == accepted[True]*3**(len(fs)-1) == len(units)
    if n == 275:
        print("repeated example", n, len(units), "full and torus", accepted[False], accepted[True])
    assert passes(n, (0, 0), False, counts)
    for x in product(range(n), repeat=2):
        if x != (0, 0) and gcd(norm(x), n) > 1:
            assert not prime and not passes(n, x, False, counts)
    counts["moduli"] += 1
    counts["primes"] += prime
    counts["units"] += len(units)


if __name__ == "__main__":
    elliptic()
    pencils()
    totals = Counter()
    for value in range(5, 162, 2):
        if value % 9 in (2, 5):
            audit(value, totals)
    audit(275, totals)
    print("algebra", dict(totals))
