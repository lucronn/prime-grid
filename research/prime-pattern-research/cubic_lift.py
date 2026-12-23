"""Auxiliary roots, integer transfers and cubic projector checks on the TF64 controls."""

from collections import Counter
from functools import cache
from itertools import combinations
from math import gcd, isqrt
from time import perf_counter

import numpy as np

from binary_rank import timed
from cubic_period import SPLIT, characters
from dyadic import prove
from dyadic_check import replay
from overlap_check import factor
from structure import primes_through


def pool():
    small = primes_through(64)
    cases = {}
    for n in (7, 9, 11):
        for k in range(1, 65, 3):
            value = (k << n)-1
            if all(value % p for p in small):
                cases.setdefault(value, (n, k))
    assert len(cases) == 25
    return cases


def fields():
    for size in (1, 2):
        for factors in combinations(SPLIT, size):
            for inverse in range(size):
                d, labels = characters(factors, inverse)
                yield len(labels), 2*d[0]-d[1], d[1], labels


def cubic(a, b, m, x):
    return a**3-3*m*a*b*b-m*x*b**3


@cache
def roots(p, m, x):
    values = np.arange(p, dtype=np.int64)
    assert p < 2**18 and m < 600
    return tuple(map(int, np.flatnonzero(cubic(values, 1, m, x) % p == 0)))


def lift(u, ell, n, m, x):
    modulus = ell
    while modulus < 1 << n:
        # One Hensel step can at most double the precision.
        step = ell
        while step < modulus and step*modulus < 1 << n:
            step *= ell
        modulus *= step
        u = (u-cubic(u, 1, m, x)*pow(3*(u*u-m), -1, modulus)) % modulus
    assert cubic(u, 1, m, x) % modulus == 0 and modulus//ell < 1 << n
    return u, modulus


def rational(u, modulus):
    limit = isqrt((modulus-1)//2)
    a, b = modulus, u
    c, d = 0, 1
    while b > limit:
        quotient = a//b
        a, b, c, d = b, a-quotient*b, d, c-quotient*d
    if abs(d) > limit or gcd(b, d) != 1:
        return None
    assert (b-u*d) % modulus == 0 and gcd(d, modulus) == 1
    return (b, d) if d > 0 else (-b, -d)


def projector(u, modulus, m):
    inverse = pow(3*(u*u-m), -1, modulus)
    return tuple(c*inverse % modulus for c in (u*u-3*m, u, 1))


def matrix(e, m, x):
    # Columns of multiplication by E on 1, U, U^2.
    a, b, c = e
    return ((a, m*x*c, m*x*b),
            (b, a+3*m*c, 3*m*b+m*x*c),
            (c, b, a+3*m*c))


def determinant(rows):
    (a, b, c), (d, e, f), (g, h, i) = rows
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)


def verify_projector(e, value, m, x):
    rows = matrix(e, m, x)
    if (sum(rows[i][i] for i in range(3))-1) % value:
        return False
    if any((sum(a*b for a, b in zip(row, e))-coeff) % value
           for row, coeff in zip(rows, e)):
        return False
    u = (6*m*e[1]+3*m*x*e[2]) % value
    return cubic(u, 1, m, x) % value == 0


def centered(value, modulus):
    return (value+modulus//2) % modulus-modulus//2


def proposals(ell, n, m, x):
    results = []
    for a in roots(ell, m, x):
        if 3*(a*a-m) % ell == 0:
            continue
        u, modulus = lift(a, ell, n, m, x)
        e = projector(u, modulus, m)
        small = tuple(centered(v, modulus) for v in e)
        for element in (e, small):
            assert verify_projector(element, modulus, m, x)
            det = determinant(matrix(element, m, x))
            assert det != 0 and det % (modulus*modulus) == 0
        results.append(((u, 1), (centered(u, modulus), 1), rational(u, modulus), e, small))
    return results


def odd_branches(n, m, x, y):
    even, modulus = lift(0, 2, n+1, m, x)
    delta = 9*m*y*pow(3*(even*even-m), -1, modulus) % modulus
    assert (delta*delta-12*m+3*even*even) % modulus == 0
    modulus //= 2
    out = []
    for sign in (-1, 1):
        u = ((-even+sign*delta)//2) % modulus
        assert u % 2 and cubic(u, 1, m, x) % modulus == 0
        out.append(((u, 1), (centered(u, modulus), 1), rational(u, modulus), None, None))
    assert (out[0][0] == out[1][0]) == (y % modulus == 0)
    return out


def controls():
    costs = Counter()
    with timed(costs, "pool"):
        cases = pool()
    with timed(costs, "labels"):
        factors = {v: factor(v, primes_through(isqrt(v))) for v in cases}
        primes = {v for v in cases if factors[v] == [(v, 1)]}
    assert len(primes) == 19
    for name in ("uniform", "TF997"):
        with timed(costs, name):
            extra = primes_through(997) if name == "TF997" else ()
            selected = [v for v in cases if all(v == p or v % p for p in extra)]
            hits = {v for v in selected if prove(*cases[v])}
            assert hits == primes and all(replay(*cases[v]) for v in hits)
        print(name, len(selected), len(hits), "ms", 1000*(costs["pool"]+costs[name]))
    counts = Counter()
    methods = ("integer", "centered", "rational", "projector", "centered projector")
    start = perf_counter()
    for m, x, y, labels in fields():
        odd = next(p for p in primes_through(257)[2:] if m*x*y % p and labels[p % m] == 0)
        banks = {}
        for mode, ell in (("dyadic", 2), ("odd", odd)):
            with timed(costs, "lifts"):
                for n in (7, 9, 11):
                    branches = proposals(ell, n, m, x)
                    banks[mode, n] = branches
                    assert len(branches) == (3 if ell != 2 else int(labels[2] == 0))
                    if ell == 2 and branches:
                        branches.extend(odd_branches(n, m, x, y))
                        counts["dyadic branch triples"] += 1
                        counts["odd collisions"] += branches[1][0] == branches[2][0]
            counts[mode, "fields with branch"] += bool(branches)
        for v, (n, k) in cases.items():
            assert gcd(3*m*x*y, v) == 1
            local = [labels[p % m] for p, _ in factors[v]]
            assert all(len(roots(p, m, x)) == (0 if code else 3)
                       for (p, _), code in zip(factors[v], local))
            assert sum(code*e for code, (_, e) in zip(local, factors[v])) % 3 == labels[v % m]
            if labels[v % m]:
                counts["nonzero global"] += 1
                continue
            category = "prime" if v in primes else "composite"
            counts[category, "root exists"] += not any(local)
            for mode, ell in (("dyadic", 2), ("odd", odd)):
                if v % ell == 0:
                    counts[mode, "shared"] += 1
                    continue
                counts[mode, category] += 1
                branches = banks[mode, n]
                counts[mode, category, "available"] += bool(branches)
                with timed(costs, "attempts"):
                    for i, method in enumerate(methods):
                        passed = False
                        for row in branches:
                            candidate = row[i]
                            if candidate is None:
                                continue
                            if i < 3:
                                a, b = candidate
                                passed |= gcd(b, v) == 1 and cubic(a, b, m, x) % v == 0
                            else:
                                passed |= verify_projector(candidate, v, m, x)
                        if passed:
                            assert not any(local)
                            print("verified proposal", mode, method, "m, x, ell, N", m, x, ell, v)
                            counts[mode, category, method] += 1
    print("controls", {key: value for key, value in counts.items() if value})
    print("ms incl references, bank, attempts", 1000*(perf_counter()-start),
          1000*costs["lifts"], 1000*costs["attempts"])


if __name__ == "__main__":
    controls()
