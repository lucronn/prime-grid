"""A weighted incidence bound on arbitrary clipped Gaussian product screens."""

from collections import Counter
from decimal import Decimal as D, localcontext
from fractions import Fraction
from itertools import accumulate
from math import ceil, isqrt

from flint import arb, ctx

from gfn_gaussian_check import LOW, HIGH, M, signed_sample


def counts(limit):
    """One representative x>0, y>=0 for each orbit under the four units."""
    result = [0]*(limit+1)
    for x in range(1, isqrt(limit)+1):
        for y in range(isqrt(limit-x*x)+1):
            if x % 3 or y % 3:
                result[x*x+y*y] += 1
    return result


def bound(low, high, cut, multiplicity):
    assert cut*cut >= high and cut < len(multiplicity)
    ordinary = list(accumulate(multiplicity))
    weights = [0]+[1+isqrt((2**40-1)//r) for r in range(1, cut+1)]
    weighted = list(accumulate(multiplicity[r]*weights[r] for r in range(cut+1)))
    # All neighbors of a vertex above cut lie on a single short interval.
    outside, last = 0, 0
    for b in range(1, high//(cut+1)+1):
        start = (b*low+high-1)//high
        size = ordinary[b]-ordinary[start-1]
        if size > outside:
            outside, last = size, b
    # Weighted degree divided by two. Compare the exact rational numbers.
    top, bottom, row = 0, 1, 0
    for r in range((low+cut-1)//cut, cut+1):
        if not multiplicity[r]:
            continue
        start, stop = (low+r-1)//r, min(cut, high//r)
        if stop < start:
            continue
        total = weighted[stop]-weighted[start-1]
        if total*bottom > top*2*weights[r]:
            top, bottom, row = total, 2*weights[r], r
    return outside, Fraction(top, bottom), last, row


def best_cut(low, high, first, last):
    mult = counts(last)

    def at(cut):
        exterior, interior, _, _ = bound(low, high, cut, mult)
        return max(exterior, interior)

    # The two certified terms are monotone in opposite directions.
    lo, hi = first, last
    while lo < hi:
        mid = (lo+hi)//2
        exterior, interior, _, _ = bound(low, high, mid, mult)
        if exterior <= interior:
            hi = mid
        else:
            lo = mid+1
    optimum = min((at(r), r) for r in (lo, max(first, lo-1)))
    return optimum, lo, mult


def controls():
    checked = 0
    for high in (4, 8, 10, 13):
        mult = counts(high)
        norms = [r for r, n in enumerate(mult) for _ in range(n)]
        # Verify the orbit census by enumerating all signed coordinates.
        radius = isqrt(high)
        signed = [0]*(high+1)
        for x in range(-radius, radius+1):
            for y in range(-radius, radius+1):
                r = x*x+y*y
                if r <= high and (x % 3 or y % 3):
                    signed[r] += 1
        assert signed == [4*v for v in mult]
        for low in (1, high//2, high-1, high):
            first = 1+isqrt(high-1)
            (cap, _), _, _ = best_cut(low, high, first, high)
            assert cap == min(max(bound(low, high, r, mult)[:2]) for r in range(first, high+1))
            cap = Fraction(cap)
            adj = [sum(1 << j for j, b in enumerate(norms) if low <= a*b <= high)
                   for a in norms]
            # For fixed X the worst Y for edges-cap*(|X|+|Y|) keeps all
            # positive columns, so this maximizes over every second subset.
            for x in range(1 << len(norms)):
                gain = sum(max(0, (mask&x).bit_count()*cap.denominator-cap.numerator)
                           for mask in adj)
                assert gain <= cap.numerator*x.bit_count()
                checked += 2**len(norms)
    print("Subsets covered by exact small maximization", checked)


def even_at_most(end, bits):
    return (end >> bits)-(end >> (bits+1))


def suffix_classes():
    """Count by powers of 1+i, then by the two-part of the one even coordinate."""
    classes = Counter()
    cumulative = []
    for v in range(HIGH.bit_length()):
        low = ((LOW-1) >> v)+1
        high = HIGH >> v
        total = 0
        for a in range(1, isqrt(high)+1):
            below = isqrt(max(0, low-1-a*a))
            top = isqrt(high-a*a)
            # All open-octant pairs in the scaled annulus, both parities.
            upper = min(top, a-1)
            if upper > below:
                total += upper-below
                if a%3 == 0:
                    total -= upper//3-below//3
            if a%2 == 0:
                continue
            # Here a is the odd coordinate, in either position.
            for bits in range(1, top.bit_length()):
                count = even_at_most(top, bits)-even_at_most(below, bits)
                if a%3 == 0:
                    count -= even_at_most(top//3, bits)-even_at_most(below//3, bits)
                if count:
                    classes[v, bits] += 2*count
        cumulative.append(2*total)
    assert cumulative[0] == sum(classes.values()) == 9_676_776
    for v, n in enumerate(cumulative):
        assert sum(count for (w, _), count in classes.items() if w >= v) == n
    # Track exact factors of two through all 22 Gaussian doublings.
    # Truncation preserves the next valuation after normalization.
    for a, b, _ in signed_sample()[1]:
        g = a*a+b*b
        v = (g & -g).bit_length()-1
        x, y = a, b
        for _ in range(v):
            x, y = (x+y)//2, (y-x)//2
        bits = (x*y & -(x*y)).bit_length()-1
        assert (v, bits) in classes and (x*x+y*y) << v == g
        x, y = a, b
        common = 0
        for _ in range(22):
            x, y = x*x-y*y, 2*x*y
            factor = (x | y) & -(x | y)
            common = 2*common+factor.bit_length()-1
            x, y = x//factor % 2**48, y//factor % 2**48
        assert y and common+(y & -y).bit_length()-1 == v*M//2+22+bits
    print("Cumulative signed labels by norm valuation", cumulative)
    print("Nonempty suffix classes, maximum", len(classes), max(classes))
    return classes


def best_extra(classes, jobs):
    credit = 0
    for (v, bits), count in sorted(classes.items(), reverse=True):
        used = min(jobs, count)
        credit += used*(v*M//2+22+bits)
        jobs -= used
        if not jobs:
            return credit
    raise ValueError("insufficient raw labels")


def annulus(low, high):
    """Count signed octant labels with no common three, including either parity."""
    total = 0
    for a in range(isqrt(low//2)+1, isqrt(high)+1):
        below = isqrt(max(0, low-1-a*a))
        top = min(a-1, isqrt(high-a*a))
        if below < top:
            total += top-below
            if a % 3 == 0:
                total -= top//3-below//3
    return 2*total


def joint_bins(parts, classes):
    """For each bit-height floor, price all exact norm valuations favorably."""
    totals = Counter()
    bins = []
    with ctx.workprec(144):
        for i in range(parts):
            low = LOW+(HIGH-LOW+1)*i//parts
            high = LOW-1+(HIGH-LOW+1)*(i+1)//parts
            log_lead = M*(53+arb(low).log()/arb(2).log())
            # Both signs differ from the leading log by much less than 2^-90.
            height = int((log_lead-arb(2)**-90).floor().unique_fmpz())+1
            previous = 0
            for v in reversed(range(high.bit_length())):
                population = annulus(((low-1) >> v)+1, high >> v)
                count = population-previous
                assert count >= 0
                if count:
                    e_max = isqrt(high >> v).bit_length()-1
                    bins.append((height, v*M//2+22+e_max, count))
                    totals[v] += count
                previous = population
    by_v = Counter()
    for (v, _), count in classes.items():
        by_v[v] += count
    assert totals == by_v
    return bins


def cheapest(bins, jobs, mix, plain_rate):
    steps = 53*M//2
    costs = sorted(((height-2)*mix-(steps+bonus)*(mix-plain_rate), n)
                   for height, bonus, n in bins)
    total = D(0)
    for cost, count in costs:
        used = min(jobs, count)
        total += used*cost
        jobs -= used
        if not jobs:
            return total
    raise ValueError("insufficient raw labels")


def price(cap, classes):
    year = D("365.25")*86400
    jobs = 1_570_382
    extra = best_extra(classes, jobs)
    joint = {parts: joint_bins(parts, classes) for parts in (64, 128)}
    base_keys = 4800
    screen = D("1953.673723792")
    prior_mixed, prior_plain = 456_567_813_436_966, 66_045_530_868_146
    plain = 53*M//2
    print("Maximum complete signed coverage at 4800 keys", int(base_keys*cap))
    for mix, slow, old in (("6.450033048", "6.313053088", "112353.622917"),
                           ("7.252794350", "7.198244316667", "125907.975915")):
        mix, slow, old = map(D, (mix, slow, old))
        other = old-screen-(prior_mixed*mix+prior_plain*slow)/(year*1000)
        for height, bonus in ((332192808, 0), (333192839, 0), (332192808, extra)):
            initial = (jobs*((height-2-plain)*mix+plain*slow)-bonus*(mix-slow))/(year*1000)
            breakeven = int((old-other-initial)*base_keys/screen)
            print("Mixed, height, extra steps, other, initial, break-even keys", mix, height, bonus,
                  round(other, 6), round(initial, 6), breakeven)
            for survival in (100, 50, 45, 40, 35):
                keys = ceil(Fraction(jobs*100, survival)/cap)
                total = other+initial+screen*keys/base_keys
                print("Survival %, keys, total, saving %, speedup", survival, keys,
                      round(total, 6), round(100*(1-total/old), 6), round(old/total, 8))
        decisions = []
        for parts, bins in joint.items():
            cost = cheapest(bins, jobs, mix, slow)/(year*1000)
            assert cost >= initial
            budget = int((old-other-cost)*base_keys/screen)
            print("Joint bins, initial, break-even keys", parts, round(cost, 6), budget)
            for survival in (50, 45):
                keys = ceil(Fraction(jobs*100, survival)/cap)
                total = other+cost+screen*keys/base_keys
                if survival == 45:
                    decisions.append(total <= old)
                print("Joint survival %, keys, total, saving %, speedup", survival, keys,
                      round(total, 6), round(100*(1-total/old), 6), round(old/total, 8))
        assert len(set(decisions)) == 1


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable exact incidence checks")
    controls()
    (cap, cut), crossing, mult = best_cut(LOW, HIGH, 10000, 50000)
    for r in sorted({22000, crossing-1, crossing, cut}):
        print("Cut, outer, half weighted, maximizing upper norm and row", r, bound(LOW, HIGH, r, mult))
    print("Best bound, cut, clears", cap, float(cap), cut, cap < 650)
    with localcontext() as context:
        context.prec = 55
        price(cap, suffix_classes())
