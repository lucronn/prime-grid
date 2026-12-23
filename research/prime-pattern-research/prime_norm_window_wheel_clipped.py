"""Two rank extrema per supplied pair and barriers for clipped interval tests."""

from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from decimal import Decimal as D, getcontext
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, gcd, isqrt, prod

import prime_norm_window_wheel_caps as caps
import prime_norm_window_wheel_ordered as ordered


getcontext().prec = 65
PANELS = 20
RANKS = 268536
EDGES = RANKS-1
TOTAL = PANELS*EDGES
Y = 2**25
Z_BITS = 83048000
ONE_YEAR = 320*10**9*8*31557600


def horizontal(x):
    return 2*x*x+x


def vertical(z):
    return 9*z*z-2*z


def divisor_count(level):
    label = 72*level+17
    chi = (0, 1, 0, 1, 0, -1, 0, -1)
    return sum(chi[d % 8] for d in range(1, isqrt(label)+1) if label % d == 0)


def joint_pairs(start, wheel, slope, length):
    """Exact signed conic and real endpoints via the two sorted energy lists."""
    end = start + (length-1)*wheel*slope
    span = range(-isqrt(end)-1, isqrt(end)+2)
    columns = defaultdict(list)
    for z in span:
        value = vertical(z)
        if value <= end:
            columns[value % wheel].append((value, z))
    for column in columns.values():
        column.sort()
    for x in span:
        left = start-horizontal(x)
        right = end-horizontal(x)
        column = columns[left % wheel]
        lo = bisect_left(column, (left,))
        hi = bisect_right(column, (right+1,))
        for value, z in column[lo:hi]:
            yield x, z, (value-left)//wheel


def extrema(value, slope, modulus, length, nearest):
    """Minimal forbidden intervals, in inclusive edge indices."""
    gap, remainder = divmod(value, slope)
    assert remainder
    if nearest:
        rank = gap + int(2*remainder > slope)
        if (value-rank*slope) % modulus == 0:
            yield gap, gap, "near"
        return
    common = gcd(slope, modulus)
    if value % common:
        return
    period = modulus//common
    base = value//common*pow(slope//common, -1, period) % period
    left = gap-(gap-base) % period
    right = left+period
    if left >= 0:
        yield left, gap, "left"
    if right < length:
        yield gap, right-1, "right"


def greedy(intervals):
    chosen = []
    for left, right in sorted(intervals, key=lambda item: item[1]):
        if not chosen or chosen[-1] < left:
            chosen.append(right)
    return chosen


def brute_best(length, bad):
    # Every set of cuts between consecutive ranks describes a partition.
    valid = 0
    best = length
    for mask in range(1 << (length-1)):
        if all((mask >> a) % (1 << (b-a)) for a, b in bad):
            best = min(best, mask.bit_count())
            valid += 1
    assert best < length
    return best, valid


def direct_positive(values, slope, modulus, a, b, nearest):
    for value in values:
        if not a*slope <= value <= b*slope:
            continue
        for rank in range(a, b+1):
            delta = value-rank*slope
            if nearest and not -slope < 2*delta <= slope:
                continue
            if delta % modulus == 0:
                return True
    return False


def control_panels():
    stats = Counter()
    length = 7
    for start, (wheel, slope) in product((12, 43, 103), ((1, 5), (4, 6), (5, 3), (8, 9), (20, 11))):
        end = start+(length-1)*wheel*slope
        table = list(joint_pairs(start, wheel, slope, length))
        coords = range(-isqrt(end)-1, isqrt(end)+2)
        direct = [(x, z, (f-start)//wheel) for x, z in product(coords, repeat=2)
                  if start <= (f := horizontal(x)+vertical(z)) <= end and (f-start) % wheel == 0]
        assert sorted(table) == sorted(direct)
        counts = Counter(value for _, _, value in direct)
        for value in range((length-1)*slope+1):
            assert counts[value] == divisor_count(start+wheel*value)
        stats["pairs"] += len(table)
        stats["negative"] += sum(x < 0 and z < 0 for x, z, _ in table)
        stats["positive"] += sum(x > 0 and z > 0 for x, z, _ in table)
        occupied = {i for i in range(length) if counts[i*slope]}
        for modulus, nearest in product((2, 3, 4, 5, 8, 9, 19, 64), (False, True)):
            stats["nonunit"] += gcd(slope, modulus) > 1
            candidates = [interval for _, _, value in table if value % slope
                          for interval in extrema(value, slope, modulus, length, nearest)]
            needed = {(a, b) for a, b, _ in candidates if all(i not in occupied for i in range(a, b+2))}
            cuts = greedy(needed)
            assert all(any(a <= edge <= b for edge in cuts) for a, b in needed)
            forced = sum(a == b for a, b in needed)
            if nearest:
                assert len(cuts) == forced
            stats["nonlocal"] += len(cuts) > forced
            stats["forced"] += forced
            stats["cuts"] += len(cuts)
            bad = []
            for a in range(length):
                for b in range(a, length):
                    true = any(rank in occupied for rank in range(a, b+1))
                    result = true or any(a <= left and right < b for left, right, _ in candidates)
                    assert result == direct_positive(counts, slope, modulus, a, b, nearest)
                    if not true and result:
                        bad.append((a, b))
                        stats["false"] += 1
                        stats["lost side"] += not nearest and not any(
                            a <= left and right < b and side == "left" for left, right, side in candidates)
                    stats["intervals"] += 1
            best, valid = brute_best(length, bad)
            assert best == len(cuts)
            stats["partitions"] += 1 << (length-1)
            stats["valid partitions"] += valid
    assert all(stats[name] for name in ("nonlocal", "lost side", "nonunit", "positive", "negative"))
    print("panels", dict(stats))


def selberg_control():
    primes = (5, 7)
    period = prod(primes)**2
    correct = missed = 0
    for gap, limit in product((1, 2, 3, 4, 5, 7, 35), (5, 7, 35)):
        allowed = [p for p in primes if gap % p]
        for active in (allowed, primes):
            roots = {p: Q(2*(p-1), p*p) for p in active}
            support = [d for d in (1, 5, 7, 35) if d <= limit and prod(active) % d == 0]
            weight = {d: prod((roots[p]/(1-roots[p]) for p in active if d % p == 0), start=Q(1))
                      for d in support}
            total = sum(weight.values())
            coeff = {}
            for d in support:
                factors = [p for p in active if d % p == 0]
                value = (-1)**len(factors) / prod((roots[p] for p in factors), start=Q(1))
                coeff[d] = value*sum(weight[e] for e in support if e % d == 0)/total
                assert abs(coeff[d]) <= 1
            score = Q(0)
            for n in range(period):
                struck = prod(p for p in active if any(x % p == 0 and x % (p*p) for x in (n, n+gap)))
                score += sum(coeff[d] for d in support if struck % d == 0)**2
            if active == allowed:
                assert score/period == 1/total
                correct += 1
            else:
                missed += score/period != 1/total
    assert missed
    print("complete Selberg controls, ignored gap failures", correct, missed)


def moment_control():
    examples = bad_covariance = 0
    rows = list(product((0, 1, 2), repeat=3))
    for x, y in combinations(rows, 2):
        for weight in (Q(1, 4), Q(1, 2), Q(3, 4)):
            mean = weight*sum(x) + (1-weight)*sum(y)
            variance = weight*(1-weight)*(sum(x)-sum(y))**2
            second = weight*sum(t*t for t in x) + (1-weight)*sum(t*t for t in y)
            bound = second - (mean**2 + variance)/3
            if not any(x) or not any(y):
                continue
            bad_covariance += variance > weight*(1-weight)*sum((a-b)**2 for a, b in zip(x, y))
            for m in (1, 2):
                event = sum(t > 0 for t in x) <= m, sum(t > 0 for t in y) <= m
                prob = weight*event[0]+(1-weight)*event[1]
                moment = weight*sum(x)**2*event[0]+(1-weight)*sum(y)**2*event[1]
                assert bound >= (Q(1, m)-Q(1, 3))*moment
                if prob:
                    partial = weight*sum(x)*event[0] + (1-weight)*sum(y)*event[1]
                    assert partial**2 <= prob*moment
                    assert (prob*mean-partial)**2 <= prob*(1-prob)*variance
                examples += 1
    assert bad_covariance
    print("centered support tests, dropped covariance failures", examples, bad_covariance)


def offset_control():
    same = caught = checks = 0
    for q, b in ((5, 9), (7, 10), (11, 11)):
        modulus = 1 << b
        radius = 32*modulus
        atoms = [(h, (h*radius+u)//q) for h in range(1, q) for u in (0, q-1)]
        for (h1, a), (h2, b2), (h, s) in product(atoms, repeat=3):
            slope = 3+2*s
            for delta in range(-2, 3):
                if (a-b2+delta*slope) % modulus == 0:
                    same += 1
                    assert (h1-h2+2*h*delta) % q == 0
                if (a-b2+delta*slope) % 4 == 0 and (h1-h2+2*h*delta) % q:
                    caught += 1
                checks += 1
    assert same and caught
    print("offset checks, modular ties, small modulus failures", checks, same, caught)


def two_root(extra):
    # Each inert prime removed from the auxiliary sieve inflates the bound.
    log2 = D(2).ln()
    assert 2*Z_BITS + 6*26 + 200 < caps.R+240
    normalizer = caps.P1*(2*caps.R+1)*log2*D(".9999847024339")
    correction = (D(4+2*extra)/(Y-1)).exp()
    return normalizer*correction/(Z_BITS*log2-3)+D(2)**-200


def translated_stats(power, extra):
    _, pu, _, _, a, b, dev, pair, delta, _ = ordered.rates(D, 63)
    repeated = two_root(extra)
    second = b/D(2)**power + (1-D(2)**-power)*repeated
    padded = 1+D(2)**-91
    mean = TOTAL*a
    within, between = TOTAL*(EDGES-1), TOTAL*(TOTAL-EDGES)
    # dev from the ordinary flag is also valid for its translated average.
    variance = TOTAL*b + within*(pair-a*a) + between*(b*b+dev**2-a*a)
    rms = (dev-(b-a))/(b*padded).sqrt()
    dev_t = b-a+rms*(second*padded).sqrt()
    variance_t = (TOTAL*second + within*(padded*(b*b+delta*second)-a*a)
                  + between*(b*b+dev_t**2-a*a))
    if power:
        assert variance_t < variance
    else:
        assert abs(variance_t-variance) < D("1e-48")
        variance_t = variance
    contact = TOTAL*(repeated + padded*(b*b+delta*(second*b).sqrt()))
    odd = TOTAL*(pu + caps.P1*D(2)**-23)
    return mean, variance_t.sqrt(), second, contact, odd


def slope_debit(bits, power):
    fraction = D(2)**(bits+power-128)
    return 2*fraction*(fraction + D(2)**-63)/(1-D(2)**-126)


def few_support(mean, deviation, second, limit):
    coefficient = 1/D(limit)-1/D(TOTAL)
    c = ((TOTAL*second-mean**2/TOTAL)/coefficient).sqrt()
    if c >= mean:
        return D(1)
    denominator = mean**2+deviation**2
    upper = (mean*c+deviation*(denominator-c**2).sqrt())/denominator
    return upper**2


def rough_capacity():
    small = (5, 7, 13, 23, 29, 31, 37, 47)
    checked = 0
    for count in range(1, len(small)):
        budget = prod(small[:count])
        best = sum(Q(1, p-1) for p in small[:count])
        for k in range(len(small)+1):
            for group in combinations(small, k):
                if prod(group) <= budget:
                    assert sum(Q(1, p-1) for p in group) <= best
                    checked += 1
    top = D(2)**28
    base = D(Y)
    capacity = (top-base)/2 - D(".22")*(
        top.sqrt()*top.ln()**2 + base.sqrt()*base.ln()**2
        + 2*top.sqrt()*top.ln())
    required = (caps.R+100)*D(2).ln()
    assert capacity > required
    mass = (D(28)/25).ln()/2 + D(".0022")
    print("capacity checks, available and required log mass, inert penalty", checked,
          capacity, required, (2*mass).exp())
    return (Y-1)*mass


def adaptive():
    _, sd_one, _, _, _ = translated_stats(0, 0)
    coarse = (sd_one**2 + (TOTAL*(caps.OU-caps.OL))**2 + TOTAL**2*D(2)**-112).sqrt()
    for extra, cuts in ((0, 900000), (rough_capacity(), 800000)):
        mean, _, second, _, _ = translated_stats(20, extra)
        debit = slope_debit(100, 20) + D(2)**-59
        chance = few_support(mean, coarse, second, cuts+2*4519) + debit
        print("adaptive cuts, SD, ceiling", cuts, coarse, chance)
        assert chance < D(".5")


def physical():
    level_debit = D(comb(PANELS, 2))*(2*RANKS-1)*D(2)**-62 + D(2)**-59
    print("two-root bound and collision debit", two_root(0), level_debit)
    print("edge count, caps, annual bits", TOTAL, 4519, ONE_YEAR)
    for power, extra in ((0, 0), (20, 0), (20, 1000), (20, (caps.R+100)//25)):
        mean, sd, second, _, _ = translated_stats(power, extra)
        print("cut power, rough factors, mean, SD, second", power, extra, mean, sd, second)
        for bits in (44, 100):
            debit = slope_debit(bits, power) + D(2)**-59
            for cuts in (500000, 1000000):
                bound = few_support(mean, sd, second, cuts + 2*4519)
                print("step exponent above r, cuts, ceiling", bits, cuts, min(1, bound+debit))
            if power == 20 and not extra:
                assert bound+debit < D(".5")
    adaptive()
    for power in (54, 55, 56):
        mean, sd, second, contact, odd = translated_stats(power, 2)
        print("traffic power, mean, SD, contacts, odd", power, mean, sd, contact, odd)
        for site_count in (1, 2):
            debit = slope_debit(10, power)+level_debit
            headroom = site_count*mean - D(ONE_YEAR)/2**power
            loss = site_count*(sd/2+contact)+(site_count-1)*odd
            chance = max(D(0), 1-debit-loss/headroom) if headroom > 0 else D(0)
            print("site multiplier, probability above annual traffic", site_count, chance)
        if power == 55:
            assert chance > D(".95")
            for bits in (68, 69, 70, 71):
                chance = 1-slope_debit(bits, power)-level_debit-loss/headroom
                print("expanded traffic exponent, probability", bits, chance)
                assert (chance > D(".95")) == (bits <= 70)
    print("seconds per million cuts, tests and calls", (caps.YEAR-caps.CHARGED)/1000000,
          (caps.YEAR-caps.CHARGED)/2000000, (caps.YEAR-caps.CHARGED)/4539)


if __name__ == "__main__":
    control_panels()
    selberg_control()
    moment_control()
    offset_control()
    physical()
