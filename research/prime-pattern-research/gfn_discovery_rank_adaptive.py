"""Screened generalized Fermat lists under adaptive one-visit seed disclosures."""

from collections import Counter
from itertools import product
from math import gcd, log, sqrt

from flint import arb, ctx

from gfn_discovery_channels import K, inventory
from gfn_discovery_rank_messages import (
    BUDGETS, GIB, H, ORDER, TIER, Campaign, first_open, mass_bounds, penalty, two_signs,
)
from gfn_shift_four import axis


def vector(row, d):
    return tuple((p, count % d) for p, count in sorted(Counter(row).items())
                 if p != 2 and count % d)


def unit_distance(left, right, d):
    """Count exactly one nonzero coordinate in the sum, without listing pairs."""
    x = Counter(vector(row, d) for row in left)
    y = Counter(tuple((p, d-e) for p, e in vector(row, d)) for row in right)

    def erase_one(source, target):
        # The other vector may omit the differing coordinate altogether.
        total = 0
        buckets = Counter()
        for row, count in source.items():
            for i, (p, _) in enumerate(row):
                smaller = row[:i]+row[i+1:]
                total += count*target[smaller]
                buckets[smaller, p] += count
        return total, buckets

    xonly, a = erase_one(x, y)
    yonly, b = erase_one(y, x)
    both = sum(v*b[key] for key, v in a.items())
    exact = sum(len(row)*count*y[row] for row, count in x.items())
    return xonly+yonly+both-exact


def pivot_census():
    inventory()
    _, left = axis(237377, 247389)
    _, right = axis(219468, 228725)
    # Include duplicate signatures, identical primes on both sides and dyadic terms.
    sample = [(2,), (5,), (5,), (5, 5), (7, 7, 7), (5, 7), (5, 5, 7), (11, 13)]
    excess = 0
    for d in range(2, 11):
        for x, y in ((sample, sample), (left[::113], right[::109])):
            direct = sum(len(vector(u+v, d)) == 1 for u, v in product(x, y))
            assert direct == unit_distance(x, y, d)
        count = unit_distance(left, right, d)
        phi = sum(gcd(i, d) == 1 for i in range(1, d))
        excess += phi*count
        print("Modulus, exceptional pairs, totient", d, count, phi)
    # A primitive two-seed row can leave a nonunit after its pivot.
    assert gcd(1, 4) == 1 and sum((4*i) % 12 == 0 for i in range(12)) == 4
    print("Total excess bound", excess)
    return excess


def adaptive_penalty(bounds, bits, excess=None):
    """Cauchy over paths and sets with either the worst or the physical pivot cost."""
    terms, result = bounds
    previous = arb(1)
    for r, total, variance, scale in terms:
        if excess is None:
            weight = 10*r*total
        else:
            weight = r*total+excess*(arb(H)/2).exp()*previous
        y = r*(bits*arb(2).log()*weight/(K-10*r)+50*r*r*total/(K-10*r-1))
        pinsker = (total*y/2).sqrt()
        variable = (2*y*variance/total).sqrt()+(arb(1)/2-arb(1)/(6*r))*y
        assert pinsker < variable or pinsker > variable
        result += scale*min(pinsker, variable)
        previous = total
    return result


def compare(campaign, excess):
    q = campaign.q
    bounds = mass_bounds(campaign, TIER, q, True)
    for bits in (1 << 20, GIB):
        prior = penalty(bounds, bits)
        for cap in (None, excess):
            price = adaptive_penalty(bounds, bits, cap)
            half = first_open(q, lambda t: campaign.absolute(t)-price)
            match = first_open(q, lambda t: campaign.ordered(t)-price)
            assert min(half, match) > TIER
            if cap is not None:
                assert price < prior and 1000*match > 995*q
            print("Bits, excess, penalty, half and match, possible cut %",
                  bits, cap, price.str(15), half, match, round(100*(q-match)/q, 7))
            print("Prior-job margins", (campaign.absolute(half-1)-price).str(10),
                  (campaign.ordered(match-1)-price).str(10))
    t = 9*q//10
    cost = adaptive_penalty(mass_bounds(campaign, t, t, True), GIB, excess)
    print("90% quota ceiling %, deficit pp", (100*(arb(".5")-campaign.absolute(t)+cost)).str(14),
          (100*(campaign.ordered(t)-cost)).str(14))


def event_controls():
    """Enumerate triples of successive binary laws through both replacement steps."""
    rates = [i/20 for i in range(1, 20)]
    checked = 0
    for a, mid, p in product(rates, repeat=3):
        first = a*log(a/mid)+(1-a)*log((1-a)/(1-mid))
        last = mid*log(mid/p)+(1-mid)*log((1-mid)/(1-p))
        length = sqrt(first)+sqrt(last)
        bound = sqrt(2*p*(1-p))*length+length**2/2-(first+last)/6
        assert abs(a-p) <= min(length/sqrt(2), bound)+1e-14
        checked += 1
    print("Binary hybrid comparisons", checked)


def transcript_controls():
    """Full table for a four-seed protocol with either two or three charged visits."""
    k = 12
    laws = [Counter() for _ in range(4)]
    for x, y, z, w in product(range(k), repeat=4):
        a = (x+2*y) % k != 0
        b = (y+z) % k != 0
        c = (z+w) % k != 0
        first = x % 2
        # After x, visit w on odd replies or z on even replies.
        second = (w if first else z) < 5
        third = (y+int(second)) % 3 == 0
        last = ((z if first else w)+third) % 3 == 0
        transcript = first, second, third, last
        if a and b and c:
            laws[0][transcript] += 1
        if b and c:
            laws[1][transcript] += 1
        # After w only b remains, after z there are no constraints.
        # Normalize each branch separately to keep the ordinary x prefix.
        if not first or b:
            laws[2][transcript] += k if first else k-1
        laws[3][transcript] += 1
    assert [sum(law.values()) for law in laws] == [k*(k-1)**3, k*k*(k-1)**2,
                                                    k**4*(k-1), k**4]
    probabilities = [{t: count/sum(law.values()) for t, count in law.items()} for law in laws]
    assert all(len(law) == 16 for law in probabilities)
    assert all(abs(sum(p for t, p in law.items() if t[0])-.5) < 1e-14
               for law in probabilities[1:])
    costs = []
    for before, after in zip(probabilities[:-1], probabilities[1:], strict=True):
        costs.append(sum(p*log(p/after[t]) for t, p in before.items()))
    assert min(costs) > 0
    # In the original control, the y and z reports used coprime moduli.
    # Excluding z=-y then deletes one of twelve pairs in every full cell.
    assert len({(y % 3, (-y) % 4) for y in range(k)}) == 12
    # The maximally distinguishing event is the positive part.
    conditioned, ordinary = probabilities[0], probabilities[-1]
    event = [t for t in ordinary if conditioned[t] > ordinary[t]]
    p = sum(ordinary[t] for t in event)
    gain = sum(conditioned[t] for t in event)-p
    length = sum(map(sqrt, costs))
    assert 0 < gain <= sqrt(2*p*(1-p))*length+length**2/2-sum(costs)/6
    # A single joint bit can send survival over k=1024,...,2046. Its chance
    # is the telescoping product (1024-1)/2046 = 1/2.
    assert 1023*2 == 2046 and .5 > sqrt((log(2)/1014+50/1013)/2)
    print("Four-seed law sizes, stage divergences, total variation",
          [sum(law.values()) for law in laws], costs, gain)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable interval checks")
    event_controls()
    transcript_controls()
    extra = pivot_census()
    with ctx.workprec(192):
        signs = two_signs()
        for quota, _ in BUDGETS:
            compare(Campaign(quota, *signs), extra)
