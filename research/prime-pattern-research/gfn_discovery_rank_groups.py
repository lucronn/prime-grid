"""Price arbitrary disjoint queries and unrestricted common seeds in the column model."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb, factorial

from flint import arb, ctx

from gfn_discovery_channels import K
from gfn_discovery_rank_messages import (
    BUDGETS, GIB, H, LOW, SIGMA, TIER, Campaign, first_open, mass_bounds, two_signs,
)
from gfn_discovery_rank_pack import certify, controls
from gfn_shift_four import axis


# First 3.6 million 40-bit survivors, with fixed seed order from gfn_discovery_star.py.
STARS = dict(enumerate((149, 536, 2433, 5967, 12947, 21509, 33382), 2))


def multiplicity_excess():
    """Convolve all exponent histograms, including primes missing from one axis."""
    _, left = axis(237377, 247389)
    _, right = axis(219468, 228725)
    frequencies = []
    seeds = set()
    for rows in (left, right):
        counts = Counter()
        for key in rows:
            for prime, exponent in Counter(key).items():
                if prime != 2:
                    counts[prime, exponent] += 1
                    seeds.add(prime)
                    assert exponent <= 5
        frequencies.append(counts)
    pairs = Counter()
    for prime in seeds:
        a, b = [[c[prime, e] for e in range(6)] for c in frequencies]
        a[0], b[0] = len(left)-sum(a), len(right)-sum(b)
        for i, j in product(range(6), repeat=2):
            pairs[i+j] += a[i]*b[j]
    assert len(seeds) == 304 and sum(pairs.values()) == 304*2400**2
    excess = sum((e-2)*n for e, n in pairs.items() if e > 2)
    print("Multiplicities 2-10 and excess", [pairs[i] for i in range(2, 11)], excess)
    assert excess == 788333
    return excess


def group_penalty(campaign, bounds, cap, hubs, excess):
    terms, result = bounds
    previous = arb(1)
    filled = (1-campaign.upper*cap)*(1-arb(SIGMA**2)/(LOW-TIER)**2)
    for r, total, _, scale in terms:
        mass = 2*r*total+excess*(arb(H)/2).exp()*previous
        charge = r*((GIB+1)*arb(2).log()*mass/(K-10*r)+50*r*r*total/(K-10*r-1))
        small = filled*comb(TIER-cap, r)
        # The upper selected-mass bound exceeds half for the early orders only.
        large = (campaign.q+campaign.extra)**r/factorial(r)
        assert 0 < small < large < total
        assert small < total/2 or small > total/2
        assert large < total/2 or large > total/2
        selected = min(large, max(small, total/2))
        variance = selected*(1-selected/total)
        pinsker = (total*charge/2).sqrt()
        variable = (2*variance*charge).sqrt()+(arb(1)/2-arb(1)/(6*r))*charge
        assert pinsker < variable or variable < pinsker
        error = min(pinsker, variable)
        if hubs:
            error += total*r*(arb("12.5")/(K-10*r-1)).sqrt()
        result += scale*error
        previous = total
    return result


def compare(campaign, groups, excess):
    bounds = mass_bounds(campaign, TIER, campaign.q, True)
    for hubs, caps in ((False, groups), (True, STARS)):
        for width, cap in caps.items():
            cost = group_penalty(campaign, bounds, cap, hubs, excess)
            half = first_open(campaign.q, lambda t: campaign.absolute(t)-cost)
            match = first_open(campaign.q, lambda t: campaign.ordered(t)-cost)
            assert TIER < half < match < campaign.q
            saved = campaign.q-match+cap
            print("Hubs" if hubs else "Groups", width, cap, cost.str(12),
                  half-cap, match-cap, saved, round(100*saved/campaign.q, 7))


def adaptive_example():
    """Dropping local winners changes the law of an adaptively chosen partition."""
    joint = no_local = missed = picked_b = picked_b_hit = hits_b = 0
    chosen = Counter()
    for x, y, z, w in product(range(3), repeat=4):
        a, b, c, d = [(i+j) % 3 != 0 for i, j in ((x, y), (z, w), (x, z), (x, w))]
        together = not a and x != 0
        joint += together
        hits_b += b
        if a or (together and b):
            continue
        no_local += 1
        options = {"C": c, "D": d} if together else {"B": b, "C": c, "D": d}
        best = max(options, key=options.get)
        chosen[best] += 1
        missed += not options[best]
        picked_b += best == "B"
        picked_b_hit += best == "B" and b

    def naive(probability):
        return probability/9+(1-probability)/3

    assert joint == 18 and no_local == 15 and chosen == {"B": 7, "C": 6, "D": 2}
    assert naive(Fraction(joint, 81)) == Fraction(23, 81)
    assert naive(Fraction(2, 3)) == Fraction(no_local, 81)
    assert missed == 1 and Fraction(no_local, 3) == 5
    assert picked_b == 7 and Fraction(picked_b_hit, hits_b) == Fraction(1, 9)
    print("Adaptive assignments, local misses, true vs independent all misses", 81, no_local, missed, 5)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all checks")
    adaptive_example()
    controls()
    limits = certify()
    extra = multiplicity_excess()
    with ctx.workprec(192):
        signs = two_signs()
        for quota, _ in BUDGETS:
            print("Primary quota", quota)
            compare(Campaign(quota, *signs), limits, extra)
