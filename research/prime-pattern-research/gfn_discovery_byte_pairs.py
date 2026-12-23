"""Exact small integer feasibility check for two byte-dot accumulators in GFN tests."""

from collections import defaultdict
from itertools import product

import numpy as np

from gfn_discovery_parity_grid import PRIMES
from gfn_discovery_tiles_fields import prime


def det(x, y):
    return x[0]*y[1]-x[1]*y[0]


def combine(a, x, b, y):
    return a*x[0]+b*y[0], a*x[1]+b*y[1]


def divide(x, k, bound):
    if max(map(abs, x)) <= bound*k and x[0] % k == x[1] % k == 0:
        return x[0]//k, x[1]//k
    return None


def within(center, error, step):
    """All n with |step*n - center| <= error."""
    return range(-((error-center)//step), (center+error)//step+1)


def nonzero_offsets(radius):
    # Rotate the two byte coordinates by a multiple of 90 degrees.
    for x in range(1, radius+1):
        for y in range(1-x, x+1):
            yield x, y


def vectors(h, cross, bound):
    """All v in the box with det(v,h) = cross and h[0] > 0."""
    x, y = h
    for first in range(-bound, bound+1):
        second, rem = divmod(first*y-cross, x)
        if rem == 0 and abs(second) <= bound:
            yield first, second


def starts(h, c0, c1, area, bound):
    # area*h = c0*v1 - c1*v0. At least one cross product is nonzero.
    if c0 == 0:
        if c1:
            for v1, v0 in starts(h, c1, c0, -area, bound):
                yield v0, v1
        return
    for v0 in vectors(h, c0, bound):
        value = combine(area, h, c1, v0)
        v1 = divide(value, abs(c0), bound)
        if v1 is not None:
            yield v0, v1 if c0 > 0 else (-v1[0], -v1[1])


def independent(base, q, cap):
    """det(d0,d1) = k*q > 0, k*d2 = a*d0 + b*d1."""
    bound = base//2
    for k, a, b in product(range(1, cap+1), range(-cap, cap+1), range(-cap, cap+1)):
        if not (a or b):
            continue
        f = k*base**2-b*base-a
        assert k*k < f < q
        for h in nonzero_offsets((k+abs(a)+abs(b))//2):
            limit = bound*(abs(h[0])+abs(h[1]))
            for area in within(k*k*q, (base+1)*limit, f):
                if abs(area) > 2*bound**2:
                    continue
                target = f*area-k*k*q
                for c0 in within(target, limit, base):
                    c1 = base*c0-target
                    if abs(c0) > limit:
                        continue
                    c2, rem = divmod(a*c0+b*c1, k)
                    if rem or abs(c2) > limit:
                        continue
                    c3, rem = divmod(a*c1+b*c2, k)
                    if rem or abs(c3) > limit:
                        continue
                    for u, v in starts(h, c0, c1, area, bound):
                        w = divide(combine(1, combine(a, u, b, v), 1, h), k, bound)
                        if w is None:
                            continue
                        z = divide(combine(1, combine(a, v, b, w), base, h), k, bound)
                        if z is not None:
                            yield u, v, w, z


def parallel(base, q, cap):
    """det(d0,d2) = k*q > 0, k*d1 = a*d0."""
    bound = base//2
    radius = (base+1)*bound
    for k, a in product(range(1, cap+1), range(-cap, cap+1)):
        if a == 0:
            continue
        for h in nonzero_offsets((k+abs(a))//2):
            for c0 in within(k*k*q, 2*radius*bound*k, base**3):
                for u in vectors(h, c0, bound):
                    v = divide(combine(a, u, 1, h), k, bound)
                    if v is None:
                        continue
                    w = divide(combine(a, v, base, h), k, bound)
                    if w is None:
                        continue
                    x, y = combine(base, u, -1, v)
                    if x == 0:
                        continue  # A weight on just one byte cannot support all four powers.
                    target = base*det((x, y), w)-k*q
                    for first in range(-bound, bound+1):
                        second, rem = divmod(target+y*first, x)
                        if rem == 0 and abs(second) <= bound:
                            yield u, v, w, (first, second)


def record(samples, words, base, q):
    """Restore both coordinate orders and signs, then check the four exact powers."""
    for first, sx, sy in product((0, 1), (-1, 1), (-1, 1)):
        v = tuple((sx*p[first], sy*p[1-first]) for p in words)
        x, y = combine(base, v[0], -1, v[1])
        if not x or not y:
            continue
        weight = -x*pow(y, -1, q) % q
        m = (v[0][0]+weight*v[0][1]) % q
        if m:
            assert all((a+weight*b-m*base**j) % q == 0 for j, (a, b) in enumerate(v))
            samples[weight, m].add(v)


def solve(base, q):
    bound = base//2
    radius = (base+1)*bound
    cap = 2*radius**2//q
    assert q % 2 and prime(q) and base % 2 == 0 and 2*bound*radius < min(q, base**3)
    assert 1 <= cap <= 2
    samples = defaultdict(set)
    for generate in (independent, parallel):
        for words in generate(base, q, cap):
            z = [combine(base, u, -1, v) for u, v in zip(words, words[1:])]
            assert all(det(z[i], z[j]) % q == 0 for i, j in ((0, 1), (0, 2), (1, 2)))
            assert det(z[0], z[1]) or det(z[0], z[2])
            record(samples, words, base, q)
    return samples


def brute(base, q, workspace, digits=4):
    """Direct enumeration at small bases, including ties in the relaxed byte box."""
    bound = base//2
    points = list(product(range(-bound, bound+1), repeat=2))
    a, b = np.array(points, dtype=np.int32).T
    weights = np.arange(q, dtype=np.int32)[:, None]
    first = (a+b*weights) % q
    allowed = workspace[:q, :q]
    allowed.fill(False)
    allowed[weights, first] = True
    keep = first != 0
    current = first
    for _ in range(digits-1):
        current = (base*current) % q
        keep &= allowed[weights, current]
    result = defaultdict(set)
    for i, j in zip(*np.nonzero(keep), strict=True):
        m = int(first[i, j])
        positions = [[points[t] for t in np.flatnonzero(first[i] == m*base**h % q)]
                     for h in range(digits)]
        result[int(i), m].update(product(*positions))
    return result


def controls():
    positive = negative = triples = 0
    workspace = np.empty((2592, 2592), dtype=bool)
    for base in (4, 6, 8):
        radius = (base+1)*(base//2)
        for q in range(2*radius**2//3+1, 2*radius**2+1):
            if q % 2 == 0 or not prime(q):
                continue
            actual = solve(base, q)
            assert actual == brute(base, q, workspace)
            positive += bool(actual)
            negative += not actual
            if not actual and not triples:
                triples = len(brute(base, q, workspace, 3))
                print("Reduced base, field, three-byte ratios and coefficients", base, q, triples)
    print("Exhaustive small panels with and without solutions", positive, negative)
    assert (positive, negative, triples) == (50, 295, 56)


def joint_bounds():
    """Square the determinant inequality to keep the dimension tests integral."""
    radius = 257*128
    assert max(PRIMES) < 257*256**3
    for outputs in range(1, 9):
        limits = []
        for q in PRIMES:
            r = outputs
            while (r*radius**2)**r < q**(2*outputs):
                r += 1
            limits.append(r)
        print("Outputs, minimum columns across fields, maximum minimum",
              outputs, min(limits), max(limits))
    assert set(limits) == {15}


def main():
    if not __debug__:
        raise RuntimeError("Enable arithmetic controls")
    controls()
    assert len(PRIMES) == 64 and max(PRIMES) == 1_103_626_241
    totals = []
    for q in PRIMES:
        cases = solve(256, q)
        by_weight = defaultdict(set)
        for weight, m in cases:
            by_weight[weight].add(min(m, q-m))
        assert all(len(values) == 1 for values in by_weight.values())
        signed = [(w, m) for (w, m), options in cases.items()
                  if any(max(max(v) for v in row) < 128 for row in options)]
        if cases:
            print("Field, relaxed, signed, example", q, len(cases), len(signed), next(iter(cases)))
            totals.append((q, len(cases), len(signed)))
        if q in PRIMES[:6]:
            assert not cases
    assert len(totals) == 8 and sum(n for _, n, _ in totals) == 96
    assert sum(n for _, _, n in totals) == 42
    joint_bounds()


if __name__ == "__main__":
    main()
