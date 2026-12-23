"""Certify a permanent count of ambiguous unit spacings from eight digits."""
from collections import Counter, defaultdict
from math import gcd
from pathlib import Path
from sys import argv

from prime_thirteen_endings_check import classes, signed

UNITS = (1, 3, 7, 9)


def primitive(key):
    n, x, y, z = key
    terms = [n//10, 3*x, 30*y, 100*z]
    while terms[0] == 0:  # safe because t is a unit
        terms.pop(0)
    while terms[-1] == 0:
        terms.pop()
    content = gcd(*terms)*(1 if terms[0] > 0 else -1)
    return tuple(a//content for a in terms), abs(content)


def evaluate(poly, r):
    return sum(a*r**i for i, a in enumerate(poly))


def derivative(poly, r):
    return sum(i*a*r**(i-1) for i, a in enumerate(poly) if i)


def unit_roots(poly):
    return [r for r in UNITS if evaluate(poly, r) % 10 == 0]


def collect():
    families = defaultdict(set)
    boundary = defaultdict(set)
    for center, key, _ in signed():
        poly, content = primitive(key)
        assert content % 256 and content % 625
        # A common factor can consume the whole power of 2 at small k.
        # Check such profiles directly before imposing a root mod 10.
        for k in range(6, 9):
            if content % 2**(k-1):
                continue
            for r, period in classes(key, k):
                if gcd(r, gcd(period, 10)) == 1:
                    assert k == 6
                    boundary[center].update(t for t in range(r, 10**(k-1), period)
                                            if gcd(t, 10) == 1)
        roots = unit_roots(poly)
        if roots:
            assert len(roots) == 1 and gcd(derivative(poly, roots[0]), 10) == 1
            families[poly].add((center, content))
    print("Primitive degrees", Counter(len(p)-1 for p in families))
    return families, boundary


def lift(poly, k):
    root, = unit_roots(poly)
    modulus = 10
    while modulus < 10**(k-1):
        modulus *= 10
        correction = evaluate(poly, root)*pow(derivative(poly, root), -1, modulus)
        root = (root-correction) % modulus
        assert evaluate(poly, root) % modulus == 0
    return root


def tally(families, boundary, k, middle):
    modulus = 10**(k-1)
    union = set()
    by_degree = Counter()
    for poly, scales in families.items():
        root = lift(poly, k)
        here = set()
        for center, content in scales:
            if middle and not center:
                continue
            if content % 2**(k-1) == 0:
                assert k == 6
                continue
            period = modulus//gcd(content, modulus)
            assert period % 10 == 0
            here.update(range(root % period, modulus, period))
        if k >= 8:
            assert union.isdisjoint(here)
        union.update(here)
        by_degree[len(poly)-1] += len(here)
    if k == 6:
        for center, cases in boundary.items():
            if center or not middle:
                union.update(cases)
    print(k, "center" if middle else "three", len(union), "before merging", by_degree)
    return union


def main(folder):
    families, boundary = collect()
    for middle in (True, False):
        sizes = []
        for k in range(6, 10):
            bad = tally(families, boundary, k, middle)
            if k <= 7:
                direct = (folder/f"digits{k}.txt").read_text()
                assert bad == {i for i,s in enumerate(direct) if gcd(i, 10) == 1
                               and (s == "0" if middle else s != "2")}
            if sizes:
                assert {i % 10**(k-2) for i in bad} <= previous
            previous = bad
            sizes.append(len(bad))
        assert sizes[1] != sizes[2] == sizes[3]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all checks")
    main(Path(argv[1]))
