"""Projection energy of occupancy flags on a finite product of independent symbols."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import log2, prod

SIZES = (5, 7, 11)
INPUTS = tuple(product(*map(range, SIZES)))
PARTITIONS = ((0, 0, 0), (0, 0, 1), (0, 1, 0), (0, 1, 1), (0, 1, 2))


def law(symbols, roots):
    return tuple(next((p for p, value, root in zip(SIZES, symbols, address)
                       if value == root), 0) for address in zip(*roots))


def spectrum(records, signs=None):
    """Invert the exact squared conditional norms on all coordinate subsets."""
    if signs is None:
        signs = (1,)*len(INPUTS)
    weights = {}
    for mask in range(1 << len(SIZES)):
        kept = tuple(i for i in range(len(SIZES)) if mask >> i & 1)
        counts = Counter()
        for x, value, sign in zip(INPUTS, records, signs):
            counts[tuple(x[i] for i in kept), value] += sign
        norm = F(sum(c*c for c in counts.values())*prod(SIZES[i] for i in kept),
                 len(INPUTS)**2)
        weights[mask] = norm-sum(w for s, w in weights.items() if s & mask == s)
    assert min(weights.values()) >= 0 and sum(weights.values()) == 1
    return weights


def noise_check(records, weights):
    """At retention 1/p compare the support formula to the two-copy experiment."""
    sizes = {s: prod(p for i, p in enumerate(SIZES) if s >> i & 1) for s in weights}
    total = 0
    for x, result in zip(INPUTS, records):
        for y, second in zip(INPUTS, records):
            if result == second:
                total += prod(p*int(a == b)+p-1 for p, a, b in zip(SIZES, x, y))
    agree = F(total, len(INPUTS)**3)
    assert agree == sum(w/sizes[s] for s, w in weights.items())
    signs = tuple((-1)**sum(x) for x in INPUTS)
    signed = spectrum(records, signs)
    assert sum(w/sizes[s] for s, w in signed.items()) < agree
    assert sum(w for s, w in signed.items() if sizes[s] <= 10) <= 10*agree


def check():
    n = 3
    survival = prod(F(p-1, p) for p in SIZES)
    assert survival > F(1, 2)
    ratios = []
    wrong = strict = 0
    for roots in product(PARTITIONS, repeat=len(SIZES)):
        first = tuple(law(x, roots) for x in INPUTS)
        bitmap = tuple(tuple(map(bool, hits)) for hits in first)
        anon, labeled = spectrum(bitmap), spectrum(first)
        if len(ratios) in (0, 62, 124):
            noise_check(bitmap, anon)
        deficit = sum(F(n-len(set(group)), p-1) for group, p in zip(roots, SIZES))
        means = [0., 0.]
        for i, p in enumerate(SIZES):
            a, f = (sum(w for s, w in data.items() if s >> i & 1)
                    for data in (anon, labeled))
            later = prod(F(q-1, q) for q in SIZES[i+1:])
            assert f*later <= a <= f
            strict += a < f
            distinct = len(set(roots[i]))
            assert a >= F(2*distinct, p)*survival*(1-F(n+1, 2*p))
            other = prod(F(q-2, q) for q in SIZES if q != p)
            separate = 2*n*survival/p-F(n*(n-1), p*p)*other
            if all(len(set(group)) == n for group in roots):
                assert a == separate
            wrong += a != separate
            means[0] += log2(p)*float(a)
            means[1] += log2(p)*float(f)
        ratios.append(means[0]/means[1])
        for i, j in combinations(range(len(SIZES)), 2):
            p, q = SIZES[i], SIZES[j]
            joint = sum(w for s, w in anon.items() if s >> i & 1 and s >> j & 1)
            bound = 4*n*n*(survival*F(p*q, (p-1)*(q-1)))**2/(p*q)
            assert joint <= bound*(1+deficit/(n*survival))
    assert wrong and strict
    print("laws, strict coordinate savings, errors assuming disjointness",
          len(ratios), strict, wrong)
    print("minimum and maximum mean cost ratios", min(ratios), max(ratios))


def tails():
    # Rational enclosures for the reference supply, using ln(2) > .693.
    cutoff = 2**32
    err = 1/(2*(32*F(693, 1000))**2-1)
    assert 80*err+F(40, cutoff) < F(".09")
    survival = F(".798")
    assert F(4, 5)*(1-err)/(1+err) > survival
    n = 7_000_000
    for loss, target in (("0", ".00173"), (".001", ".00418"), (".01", ".0261")):
        eta = F(loss)
        retained = (1-eta)*(1-F(n+1, 2*cutoff))
        mean = 2*n*survival*F("7.91")*retained
        correction = 1+F("8.09")*eta/(32*survival*(1-F(1, cutoff)))
        relative = correction/(1-F(1, cutoff))**4/retained**2-1+40/mean
        keep = relative/(relative+(1-2_540_000/mean)**2)
        assert mean > 87_410_000 and keep < F(target)
        print("fraction of roots lost, lower mean, upper low-cost fraction",
              loss, float(mean), float(keep))
    # Both exponents increase linearly for every n >= 7,000,000.
    s = F(".000072")
    exceptional = n*(F(".75")-F("1.72")*F("8.09")/32)/2304
    clear = n*F(".24")*F("7.91")*(s-20*s*s)
    shift = 2_540_000*s
    assert exceptional > 957 and clear > 955 and min(exceptional, clear)-shift > 772
    print("blank tail exponent, no-fresh-hit exponent, spectral shift",
          float(exceptional), float(clear), float(shift))


if __name__ == "__main__":
    check()
    tails()
