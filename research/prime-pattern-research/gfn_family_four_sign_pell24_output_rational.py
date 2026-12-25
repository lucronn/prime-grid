"""Integer lifts of all four-product Pell output spaces. Python 3.12+.

With --table, emit the nonzero intercepts for output_rational.cpp.
Columns: destination index, pivot index, kind, shifted tail (-1 for a
wrap), two right sides, then the two five-entry integer rows. The
kind flags are 1 for paired, 2 for paired with a free axis, 4 for
unpaired and 8 for a wrap without an effective shift. A paired row
has a normal supported on two coordinates. Signs of individual
coordinates are absorbed into the signed unknown multipliers.
"""

import argparse
from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, lcm, prod, sumprod

from gfn_family_four_sign_pell24_output_shared_types import (
    FIELDS, M, PAIRS, SLOTS, TAILS, certificate, primitive,
)
from gfn_family_four_sign_pell24_output_spaces import spaces


LIMIT = 2614  # One of the six positive multipliers belongs to the pivot.


def replay_samples():
    """Check all four types against original cofactors, outside the normal tests."""
    # P, pivot, type, positive tail scales, signed one-based shift, three
    # prepared words and their actual weights in the destination field.
    samples = [
        (2015, 2105, 1, (17, 38, 35, 23, 1015), 5,
         ((0, 0, 1, 1, 0), (0, 2, 0, 0, -1), (2, 1, 0, 0, 0)),
         (478278897, 96488849, 641921128)),
        (2070, 2102, 2, (45, 94, 1, 3, 600), -5,
         ((0, 0, 1, 0, 0), (0, 2, 0, 0, 1), (1, 1, 0, -1, 0)),
         (910477757, 987111752, 658585671)),
        (2049, 2084, 4, (863, 5, 1215, 19, 58), -4,
         ((0, 1, 1, 0, -1), (0, 2, 0, 1, 0), (1, 0, 0, -1, 1)),
         (599693245, 279198883, 335755045)),
        (2010, 2105, 8, (23, 104, 4, 1301, 1172), 0,
         ((0, 0, 0, 2, -1), (0, 1, 0, -1, 1), (1, 0, 1, -1, 0)),
         (720702422, 119119338, 692677672)),
    ]
    matched = {}
    whole = prod(1+2*M*t for t in TAILS)
    for destination, head, flag, scales, shift, words, weights in samples:
        tails = [t for t in TAILS if t != head]
        p = 1+2*M*destination
        cofactor = whole//(1+2*M*head)
        s = tuple(int(shift == i+1)-int(shift == -i-1) for i in SLOTS)
        assert min(scales) > 0 and sum(scales) <= LIMIT
        assert all(sum(map(abs, w)) <= 3 for w in words)
        assert 1+2*M*head+2615*max(TAILS)+M*sumprod(map(abs, s), tails) < 2**31
        for i, t in enumerate(tails):
            difference = cofactor-whole//(1+2*M*t)
            actual = cofactor*s[i]+sum(w[i]*c for w, c in zip(words, weights, strict=True))
            assert (M*actual-scales[i]*difference) % p == 0
            assert (M*actual-(scales[i]+1)*difference) % p != 0
        if flag == 8:
            normal = (0, -1, 1, 1, 2)
            assert all(sumprod(normal, w) == 0 for w in words)
            value = sum(Fraction(scales[i]*(t-head)*normal[i], t-destination)
                        for i, t in enumerate(tails))
            assert value == Fraction(-p, 914196)
        matched[destination, head, flag] = scales
    return matched


def canonical(key):
    """Reduce by coordinate reflections, retaining the order of the slots."""
    a, b = certificate(key)
    i, j = next((i, j) for i, j in PAIRS if a[i]*b[j] != a[j]*b[i])
    # Row reduction on the first two independent columns fixes the
    # two directions. Flip each column to make the first row positive
    # on its support. The remaining relative sign is fixed on the
    # first mixed column. On the other slots take the positive sign.
    u = primitive([a[k]*b[j]-b[k]*a[j] for k in SLOTS])
    v = primitive([a[i]*b[k]-b[i]*a[k] for k in SLOTS])
    signs = [1 if (x or y) >= 0 else -1 for x, y in zip(u, v, strict=True)]
    u = tuple(map(abs, u))
    v = tuple(x*s for x, s in zip(v, signs, strict=True))
    if next((y for x, y in zip(u, v, strict=True) if x*y), 1) < 0:
        v = tuple(-y if x else y for x, y in zip(u, v, strict=True))
    return u, v


def minors(a, b):
    return [a[i]*b[j]-a[j]*b[i] for i, j in PAIRS]


def models():
    counts = Counter(map(canonical, spaces()))
    result = []
    for (u, v), count in counts.items():
        # Every sign pattern is available since the word box is invariant
        # under reflection. Check every actual orbit size independently.
        orbit = {primitive([x*s[i]*s[j] for x, (i, j) in zip(minors(u, v), PAIRS, strict=True)])
                 for s in product((-1, 1), repeat=5)}
        assert len(orbit) == count
        # A support-two relation, if present, is perpendicular to at
        # least one nonzero column. Test all such perpendiculars.
        support = min(sum(u[i]*v[j] != u[j]*v[i] for j in SLOTS)
                      for i in SLOTS if u[i] or v[i])
        free = sum(not (u[i] or v[i]) for i in SLOTS)
        assert support >= 2 and free <= 2
        result.append((u, v, support > 2, free, count))
    assert len(result) == 2240 and sum(counts.values()) == 28100
    assert sum(g for _, _, g, _, _ in result) == 885
    assert sum(n for _, _, g, _, n in result if g) == 13920
    return sorted(result)


def saturate(a, b, p):
    """Return a basis of the full integer lattice in the rational span."""
    g = gcd(*minors(a, b))
    assert g and gcd(g, p) == 1
    # Since a is primitive and the minors vanish mod g, b + c*a
    # vanishes mod g for a unique c. Use Bezout combinations of the
    # entries of a to obtain the value of b at the combination giving 1.
    d, value = 0, 0
    for x, y in zip(a, b, strict=True):
        if not x:
            continue
        if not d:
            d, value = x, y
        else:
            new = gcd(d, x)
            t = pow(x//new, -1, d//new)
            value = (((new-x*t)//d)*value+t*y) % g
            d = new
        if d == 1:
            break
    assert d == 1
    assert all((y-value*x) % g == 0 for x, y in zip(a, b, strict=True))
    b = tuple((y-value*x)//g for x, y in zip(a, b, strict=True))
    assert gcd(*minors(a, b)) == 1
    return a, b


def reduce_basis(a, b):
    """Gauss reduction of two normals, using integer operations only."""
    while True:
        if sumprod(a, a) > sumprod(b, b):
            a, b = b, a
        norm, dot = sumprod(a, a), sumprod(a, b)
        if 2*abs(dot) <= norm:
            return a, b
        nearest = (2*dot+norm)//(2*norm)
        b = tuple(y-nearest*x for x, y in zip(a, b, strict=True))


def bound(row):
    # Each of the five coordinates consumes at least one unit.
    return sum(map(abs, row))+(LIMIT-5)*max(map(abs, row))


def intercepts(a, b, inverse, p):
    """All integer right sides in the box except the zero vector."""
    la, lb = bound(a), bound(b)
    cross = [[a[i]*b[j]-a[j]*b[i] for j in SLOTS] for i in SLOTS]
    limits = [bound(row) for row in cross]
    for i in (-1, *SLOTS):
        if i < 0:
            if la < p and lb < p:
                continue
            x = y = 0
        elif not (a[i] or b[i]):
            continue  # This lead is equivalent to an unshifted head.
        else:
            x, y = inverse[i]*a[i] % p, inverse[i]*b[i] % p
            assert x or y
        # A negative lead is obtained by negating all five coordinates.
        for left in range(x-(la+x)//p*p, la+1, p):
            for right in range(y-(lb+y)//p*p, lb+1, p):
                if i < 0 and (left or right) <= 0:
                    continue  # Skip (0,0) and identify opposite wraps.
                if all(abs(a[j]*right-b[j]*left) <= limits[j] for j in SLOTS):
                    yield i, left, right


def study(table):
    catalog = models()
    samples = replay_samples()
    for field in reversed(range(len(FIELDS))):
        destination = FIELDS[field]
        p = 1+2*M*destination
        worst = [0, 0]
        counts = Counter()
        for pivot, head in enumerate(TAILS):
            tails = [t for t in TAILS if t != head]
            denominator = lcm(*(t-destination for t in tails))
            factors = [(t-head)*(denominator//(t-destination)) for t in tails]
            inverse = [M*(t-destination)*pow(t-head, -1, p) % p for t in tails]
            assert gcd(denominator, p) == 1
            for u, v, generic, free, multiplicity in catalog:
                scaled = []
                for row in (u, v):
                    values = [row[i]*factors[i] for i in SLOTS]
                    assert gcd(*values, p) == 1
                    scaled.append(primitive(values))
                a, b = reduce_basis(*saturate(*scaled, p))
                cost = max(bound(a), bound(b))
                worst[generic] = max(worst[generic], cost)
                if cost >= p:
                    assert not generic and destination == 2010
                    counts["wrap candidates"] += multiplicity
                if generic or destination != 2010:
                    assert 2*cost < p
                for i, left, right in intercepts(a, b, inverse, p):
                    assert left or right
                    if i < 0:
                        assert not generic and not free
                        flag = 8
                    elif generic:
                        assert not free
                        flag = 4
                    else:
                        assert free <= 1
                        flag = 2 if free else 1
                    counts[flag] += 1
                    key = destination, head, flag
                    if key in samples:
                        signs = [(x, -x) for x in samples[key]]
                        if any(sumprod(a, v) == left and sumprod(b, v) == right
                               for v in product(*signs)):
                            del samples[key]
                    if table:
                        print(field, pivot, flag, i, left, right, *a, *b)
        if not table:
            print(destination, "p", p, "max absolute RHS paired / generic", *worst,
                  "wrap candidates", counts["wrap candidates"],
                  "exception rows by flag", *(counts[k] for k in (1, 2, 4, 8)))
    assert not samples


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--table", action="store_true")
    study(parser.parse_args().table)
