"""Kummer lines, five-term identities and independent finite-ring checks."""

from collections import Counter
from itertools import product
from math import prod

from cubic_resolvent import jacobi, product_eis
from inert_cube_check import shift
from structure import primes_through


# Formal monomials in x, y, 1-x, 1-y, x-y. Each pair denotes a and 1-a.
ARGUMENTS = (
    ((1, 0, 0, 0, 0), (0, 0, 1, 0, 0)),
    ((0, 1, 0, 0, 0), (0, 0, 0, 1, 0)),
    ((-1, 1, 0, 0, 0), (-1, 0, 0, 0, 1)),
    ((-1, 1, 1, -1, 0), (-1, 0, 0, -1, 1)),
    ((0, 0, 1, -1, 0), (0, 0, 0, -1, 1)),
)
SIGNS = (1, -1, 1, -1, 1)


def lines(a, b):
    return a, b, tuple(x-y for x, y in zip(a, b)), tuple(x+y for x, y in zip(a, b))


def combination(columns, coeff):
    return tuple(sum(x*y for x, y in zip(row, coeff)) for row in zip(*columns))


def value(exponents, bases, n):
    return prod(pow(b, e, n) for b, e in zip(bases, exponents)) % n


def supplied():
    for i in range(5):
        for j in range(i):
            assert sum(s*(a[i]*b[j]-b[i]*a[j]) for s, (a, b) in zip(SIGNS, ARGUMENTS)) == 0
    choices = [lines(a, b) for a, b in ARGUMENTS]
    full, ordinary = Counter(), Counter()
    bases = (2, 3, -1, -2, -1)
    p = 11
    for selection in product(range(4), repeat=4):
        columns = [group[j] for group, j in zip(choices[1:], selection)]
        roots = [pow(value(col, bases, p), 7, p) for col in columns]
        found = set()
        for coeff in product(range(3), repeat=4):
            target = combination(columns, coeff)
            for j, line in enumerate(choices[0]):
                delta = [x-y for x, y in zip(line, target)]
                if any(x % 3 for x in delta):
                    continue
                root = value(coeff, roots, p)*value([x//3 for x in delta], bases, p) % p
                assert pow(root, 3, p) == value(line, bases, p)
                found.add(j)
        assert len(found) == 1
        j = found.pop()
        full[j] += 1
        if 3 not in selection:
            ordinary[j] += 1
    print("forced lines, ordinary and full", dict(ordinary), dict(full))


def representatives(a, r, s, n):
    """The four quantities use r, s, r/s, rs separately, with r³=a and s³=1-a."""
    z = r*pow(s, -1, n) % n
    arguments = ((1+r, r), (s, 1+s), (1, z), (1+a, 2-a+3*r*s))
    return [product_eis((1, -1), x) for x in arguments]


def codes(a, r, s, n):
    assert (r**3-a) % n == (s**3+a-1) % n == 0
    return [jacobi(x, n) for x in representatives(a, r, s, n)]


def finite():
    counts = Counter()
    for p in primes_through(113):
        if p < 5 or p % 9 not in (2, 5):
            continue
        exponent = pow(3, -1, p-1)
        labels = {}
        for a in range(2, p):
            r, s = pow(a, exponent, p), pow(1-a, exponent, p)
            labels[a] = shift(p, pow(r, -1, p))
            expected = labels[a]*((p+1)//3) % 3
            assert codes(a, r, s, p) == [expected]*4
            counts["arguments"] += 1
        if p <= 47:
            for x, y in product(labels, repeat=2):
                if x == y:
                    continue
                base = (x, y, 1-x, 1-y, x-y)
                args = [value(a, base, p) for a, _ in ARGUMENTS]
                assert sum(e*labels[a] for e, a in zip(SIGNS, args)) % 3 == 0
                counts["five terms"] += 1
                counts["tangent"] += x*y % p == 1
    print("inert", dict(counts))


def composite():
    for q in primes_through(997):
        if q % 3 != 1 or (5*q) % 9 not in (2, 5):
            continue
        roots = {pow(i, 3, q): i for i in range(1, q)}
        if 2 not in roots or 3 not in roots:
            continue
        n = 5*q
        base = (2, 3, -1, -2, -1)
        radical = []
        for b in base:
            y = roots[b % q]
            radical.append(y+q*((b**3-y)*pow(q, -1, 5) % 5))
        labels = []
        for a, b in ARGUMENTS:
            label = codes(value(a, base, n), value(a, radical, n), value(b, radical, n), n)
            labels.append(label)
        if any(None in row for row in labels):
            continue
        for values in product(*labels):
            assert sum(e*x for e, x in zip(SIGNS, values)) % 3 == 0
        print("mixed modulus, compatible radicals, labels, orientations", n, radical,
              [row[0] for row in labels], 4**5)
        return
    raise AssertionError("no regular split control")


def group():
    # Letters (block, index) have the action (i,j) -> (i+a,j+b*i+c).
    letters = list(product(range(3), repeat=2))
    elements = {tuple(3*((i+a) % 3)+(j+b*i+c) % 3 for i, j in letters)
                for a, b, c in product(range(3), repeat=3)}
    center = []
    for g in elements:
        assert all(g[g[g[i]]] == i for i in range(9))
        central = True
        for h in elements:
            gh = tuple(g[i] for i in h)
            assert gh in elements
            central &= gh == tuple(h[i] for i in g)
        if central:
            center.append(g)
    assert len(elements) == 27 and len(center) == 3
    print("group, center", len(elements), len(center))


if __name__ == "__main__":
    group()
    supplied()
    finite()
    composite()
