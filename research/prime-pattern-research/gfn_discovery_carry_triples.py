"""Independent cycle obstruction and exact three-word bounds for the two carry fixtures."""

from collections import Counter
from itertools import combinations, permutations, product
from math import gcd, prod
from random import Random

from flint import fmpz

from gfn_discovery_carry_pivot import (
    PivotPlan, axes, capacity, certify, classes, first, second, weights,
)
from gfn_discovery_parity_bridge import Bridge
from gfn_discovery_parity_check import K, LIMIT, R, center, dot, output_limit, replay
from gfn_discovery_parity_grid import PRIMES


def check_cycles(p):
    """Odd parts rule out even ratios of 2 or 1/2 along a cycle."""
    gaps = axes(p)
    odd = [[x//(x & -x) for x in row] for row in gaps]
    assert 3*max(map(max, gaps))*(capacity(p)//min(weights(p))) < min(p.fixed)
    counts = []
    for length in range(2, 6):
        colors = [c for c in product(range(6), repeat=length)
                  if all(c[i-1] != c[i] for i in range(length))]
        count = 0
        for v in permutations(range(5), length):
            if v[0] != min(v) or (length > 2 and v[1] > v[-1]):
                continue
            for c in colors:
                if length == 2 and c[0] > c[1]:
                    continue
                left = prod(odd[c[i]][v[i-1]] for i in range(length))
                right = prod(odd[c[i]][v[i]] for i in range(length))
                assert left != right
                count += 1
        counts.append(count)
    assert counts == [150, 1200, 9450, 37440]
    return counts


def sharp(q):
    """The final Base=1 branch always uses the order-four root."""
    pad = max(q-K, 2*(K-q))
    before = q+2*max(pad, (q+3)//4)
    for _ in range(8):
        restored = q+pad+(before*(q//2)+R-1)//R
        before = restored+(LIMIT*q+restored*(q//2))//R
        assert max(restored, before) < LIMIT
    plain = 0
    for bin_index in range(-2, 3):
        left = max(-before, K*bin_index-K//2)
        right = min(before, K*bin_index+K//2-1)
        if left <= right:
            for x in (left, right):
                assert ((x >> 29)+1) >> 1 == bin_index
                plain = max(plain, abs(x-bin_index*q))
    assert max(plain, (LIMIT*q+before*(q//2))//R) == output_limit(q)
    root = int(fmpz(q-1).sqrtmod(q))
    residue = abs(center(R*root, q))
    assert root*root % q == q-1 and residue == abs(center(-R*root, q))
    return max(plain, (LIMIT*q+before*residue)//R)


def triples(p):
    """Enumerate both triples by their common vertex, incident pairs and colors."""
    gaps = axes(p)
    primes = [q for q, *_ in p.fields[:5]]
    limits = [sharp(q) for q in primes]
    assert sum(sorted(limits)[-3:]) < LIMIT
    mass = weights(p)
    cap = capacity(p)
    best = None
    feasible = 0
    # Choose endpoints once, then assign the two colors in both orders.
    for m in range(5):
        others = sorted(set(range(5))-{m})
        for partner in others[1:]:
            left = {others[0], partner}
            for a, b in permutations(gaps, 2):
                raw = [a[i]*b[m] if i in left else b[i]*a[m] for i in range(5)]
                divisor = gcd(*raw)
                v = tuple(x//divisor for x in raw)
                price = dot(v, mass)
                for t in range(1, cap//price+1, 2):
                    k = tuple(x*t for x in v)
                    if all(pow(x*(p.s//q), (q-1)//2, q) == 1 for q, x in zip(primes, k)):
                        feasible += 1
                        if best is None or (price*t, k) < best:
                            best = price*t, k
                        break
    assert best is not None
    trial = PivotPlan(p, best[1])
    groups = [g for row in trial.matrix for g in classes(row) if len(g) > 1]
    assert len(groups) == 2 and all(len(g) == 3 for g in groups)
    assert len(set(groups[0]) & set(groups[1])) == 1
    sums = [sum(limits[i] for i in g) for g in groups]
    print(p.d, "feasible patterns, k, groups, narrow limits, sums",
          feasible, best[1], groups, limits, sums)
    return trial, best[1]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable cycle and signed-word assertions")
    words = {q: output_limit(q) for q in PRIMES}
    stats = Counter()
    rng = Random(20261222098)
    for base in (first(), second()):
        print(base.d, "inconsistent cycles", check_cycles(base))
        plan, k = triples(base)
        print("radius, lift with error, h", certify(plan, k, words))
        if 2*dot(k, weights(plan)) <= capacity(plan, True):
            print("even basis", certify(plan, k, words, True))
        tight = {q: sharp(q) for q, *_ in plan.fields}
        replay(plan, tight, rng, stats)
        Bridge(plan).check(rng, stats)
    assert stats["old tag fails"] and stats["wrong wrap"] and stats["missing quotient bit"]
    print("Triple replay", dict(stats))
