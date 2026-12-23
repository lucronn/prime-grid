"""Conditional cost of an 80% ranker that redistributes a fixed discovery exposure."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from functools import cache
from itertools import combinations, combinations_with_replacement
from math import ceil, comb, prod

from flint import ctx

import gfn_family_intervals as fees


menu = fees.menu
blocks = menu.blocks
recovery = blocks.RECOVERY
grid = blocks.depth.GRID
WINDOWS = fees.WINDOWS
BASE = fees.PLANS[D(1)]
RANK = fees.PLANS[D(".95")].rank
YEAR = fees.YEAR
REFERENCE = F("93490.705158")
RESERVE = 86_400_000  # One extra day for ranking, milliseconds.
UPPER = D("1.25")


def reference():
    p = grid.PROBABILITY*menu.grid.BITS(WINDOWS)
    fill = 1-blocks.loss(BASE.jobs)/BASE.jobs
    caps = (BASE.grants,)*2
    score = recovery.delivery(BASE.jobs, p, fill, fill*(1-(1-p)**BASE.jobs),
                              recovery.MASS, caps, grid.INFLATION)[0]
    debit = grid.DEBIT+D(3)/((WINDOWS << 22)-1)
    target = score-debit
    assert round(target, 15) == BASE.score
    assert menu.grid.quota(WINDOWS, target)[:2] == (BASE.jobs, BASE.grants)
    return -(1-p).ln(), target, debit


def tariff():
    """Use only the per-class endpoints and total shallow capacities."""
    with redirect_stdout(None):
        discount = fees.reductions(fees.check_counts(), 5)
    ends = []
    for b, sizes in fees.prior.CAPACITIES.items():
        for shift, size in zip(menu.SHIFTS, sizes, strict=True):
            cost = menu.unit(b-2*shift, 2*shift-1, fees.prior.RATE)
            cost += (2*shift*fees.SPAN-1)*(menu.PLAIN-menu.MIXED)
            cost -= F(int(discount[shift+10*(b-316)]), fees.TICK)
            lo, hi = max(fees.LOW, b*fees.SPAN), min(fees.HIGH, (b+1)*fees.SPAN-1)
            assert lo <= hi
            ends.append((cost+(lo-blocks.ORIGIN)*menu.MIXED,
                         cost+(hi-blocks.ORIGIN)*menu.MIXED, size))
    assert sum(size for _, _, size in ends) == menu.prefix.SIZE42
    return ends


@cache
def grants(n):
    return recovery.capacities(n, recovery.MASS)[0]+5000


def costs(n, ends):
    plan = menu.grid.depth.Plan("support", WINDOWS, n, grants(n), D(0), D(0), D(0))
    overhead = menu.charge(plan, fees.prior.TARIFF, distinct=True)
    prices = []
    for index in (0, 1):
        total = overhead+RESERVE
        left = n
        for group in sorted(ends, key=lambda row: row[index], reverse=bool(index)):
            take = min(left, group[2])
            total += take*group[index]
            left -= take
        assert left == 0
        prices.append(total/YEAR)
    assert prices[0] <= prices[1]
    return prices


@cache
def weights(n):
    """Same first-success delivery law as the incumbent, with explicit prefixes."""
    previous = D(1)
    rows = []
    for gap in recovery.MASS.gaps:
        risk = recovery.pressure(n-gap, recovery.MASS, (grants(n),)*2, grid.INFLATION)[0]
        assert 0 <= risk <= previous
        rows.append((n-gap, previous-risk))
        previous = risk
    return rows


def exposure(prefix, stock, lift):
    assert 0 <= prefix <= stock and stock%5 == 0 and 1 <= lift <= UPPER
    return prefix+(lift-1)*min(prefix, 4*(stock-prefix))


def check_marginals():
    """Enumerate heterogeneous independent successes and random draws within both tiers."""
    cases = below_low = 0
    # Candidate success probabilities are entries divided by 8. Nominal p is 2/8.
    for count in range(1, 9):
        high = 4*count//5
        low = count-high
        types = (0, 1, 3, 6)
        for group in combinations_with_replacement(types, high):
            for rest in combinations_with_replacement(types, low):
                if sum(group)+sum(rest) < 2*count:
                    continue
                for lift in (F(1), F(11, 10), F(5, 4)):
                    if sum(group) < 2*lift*high:
                        continue
                    for k in range(1, count+1):
                        draws = (min(high, k), max(0, k-high))
                        failure = F(1)
                        for tier, take in zip((group, rest), draws, strict=True):
                            total = sum(prod(8-x for x in sample)
                                        for sample in combinations(tier, take))
                            failure *= F(total, comb(len(tier), take)*8**take)
                        fraction = F(draws[1], low)
                        units = lift*draws[0]*(1-fraction)+fraction*count
                        assert units >= k and units >= lift*draws[0]+(5-4*lift)*draws[1]
                        assert failure <= (1-units/(4*k))**k
                        cases += 1
                        below_low += sum(rest) < 2*(5-4*lift)*low
    print("Random-order marginal checks, including low tier below tariff", cases, below_low)


def check_shortages():
    # Every shorter actual pool deletes high and low entries. Bound every lost prefix.
    cases = 0
    for stock in range(5, 51, 5):
        for lift in (D(1), D("1.10"), UPPER):
            for available in range(stock+1):
                high = 4*available//5
                low = available-high
                assert high <= 4*stock//5 and low <= stock//5
                for k in range(stock+1):
                    actual = lift*min(k, high)+(5-4*lift)*max(0, min(k, available)-high)
                    assert 0 <= exposure(k, stock, lift)-actual <= lift*(stock-available)
                    cases += 1
    print("Tier and shortage checks", cases)


def quote(stock, hazard, debit):
    margin = (12*RANK)//25-stock
    assert RANK == 3_591_155 and margin > 0
    shortage = blocks.loss(blocks.BLOCK)*(D(blocks.MARGIN)/margin)**3
    print("Stock, high, safety margin, expected shortage bound", stock, 4*stock//5,
          margin, round(shortage, 9))

    def score(n, lift):
        gross = sum(weight*(1-(-hazard*exposure(k, stock, lift)).exp())
                    for k, weight in weights(n))
        return gross-debit-lift*hazard*shortage

    return score


def positive_part(distance, fourth):
    """One-sided excess over a nonnegative distance from the mean."""
    assert distance >= 0
    at_zero = fourth.sqrt().sqrt()/2
    if distance == 0:
        return at_zero
    return min(at_zero, 27*fourth/(256*distance**3))


def flexible_prefix(k, lift, hazard, mean, fourth):
    """Lower bound with floor(4C/5) high entries for the realized random count C."""
    assert 0 <= k <= mean and 1 <= lift <= UPPER
    slope = 4*(lift-1)
    corner = D(5)*k/4
    loss = slope  # Conservative conversion from a fractional to an integer tier size.
    loss += (1-slope)*positive_part(mean-k, fourth)
    loss += slope*positive_part(abs(corner-mean), fourth)
    cost = hazard*loss
    if mean <= corner:
        anchor = (1-slope)*k+slope*mean
        cost += (hazard*slope)**2*fourth.sqrt()/2
    else:
        anchor = lift*k
    return max(D(0), 1-(-hazard*anchor).exp()-cost)


def check_flexible():
    """Compare with direct success products on nonintegral means and both sides of the cap."""
    cases = 0
    for population in ((0, 14, 15, 22), (13, 14, 15, 18), (25,)*4, (24, 25, 25, 26),
                       (11, 12, 12, 13), (0, 0, 0, 48)):
        actual = D(sum(population))/len(population)
        fourth = sum((c-actual)**4 for c in population)/len(population)
        for mean in (actual, actual*D(".9")):
            for lift in map(D, ("1", "1.03", "1.1", "1.25")):
                for hazard in map(D, (".000001", ".05", ".25")):
                    first = (-lift*hazard).exp()
                    last = (-(5-4*lift)*hazard).exp()
                    for k in range(1, int(mean)+1):
                        total = D(0)
                        for available in population:
                            high = min(k, 4*available//5)
                            extra = min(k, available)-high
                            total += 1-first**high*last**extra
                        bound = flexible_prefix(k, lift, hazard, mean, fourth)
                        assert bound <= total/len(population)+D("1e-55")
                        cases += 1
    print("Random-stock direct probability checks", cases)


def flexible(hazard, debit):
    mean = D(12*RANK//25)
    fourth = D(blocks.MOMENT.numerator)/blocks.MOMENT.denominator
    assert mean == 1_723_754

    def score(n, lift):
        return sum(weight*flexible_prefix(k, lift, hazard, mean, fourth)
                   for k, weight in weights(n))-debit

    return score


def bracket(fits, low, high):
    assert not fits(low) and fits(high)
    while high-low > 1:
        mid = (high+low)//2
        if fits(mid):
            high = mid
        else:
            low = mid
    assert not fits(low) and fits(high)
    return high


def detection(count, lift):
    """Independent report diagnostic. The primary test uses the actual block sizes."""
    def probabilities(p):
        term = p**count
        for hits in range(count, 0, -1):
            yield term
            term *= hits*(1-p)/((count-hits+1)*p)

    null = power = D(0)
    for misses, (uniform, alternative) in enumerate(zip(probabilities(D(".8")),
            probabilities(D(".8")*lift), strict=True)):
        if null+uniform >= D(".025"):
            print("Reports, lift, critical retained, size, power", count, lift, count-misses+1,
                  round(null, 8), round(power, 8))
            return
        null += uniform
        power += alternative
    raise AssertionError("missing binomial cutoff")


def calculate():
    check_marginals()
    check_shortages()
    check_flexible()
    hazard, target, debit = reference()
    ends = tariff()
    assert grants(BASE.jobs) == BASE.grants
    assert costs(BASE.jobs, ends)[0] <= REFERENCE <= costs(BASE.jobs, ends)[1]
    print("Exposure per job, target", hazard, target)
    minimum = ceil(-(1-target).ln()/(UPPER*hazard))
    print("Homogeneous log-hazard model job floor at 1.25 ignoring losses", minimum,
          "lower tariff years", float(costs(minimum, ends)[0]))
    budgets = {}
    for saving in (1, 5, 10):
        limit = REFERENCE*F(100-saving, 100)
        cut = bracket(lambda n: costs(n, ends)[1] > limit, minimum, BASE.jobs)-1
        budgets[saving] = cut
    for stock in (1_673_750, 1_718_750, None):
        if stock is None:
            score = flexible(hazard, debit)
            stock = 12*RANK//25
            print("Flexible pool, mean floor", stock)
        else:
            score = quote(stock, hazard, debit)
        for lift in map(D, ("1", "1.05", "1.10", "1.25")):
            top = 4*stock//5
            crossing = bracket(lambda n: score(n, lift) >= target, minimum-1, stock)
            low, high = costs(crossing, ends)
            print("Lift, score at nominal top count, jobs, grants, below, at, years, conservative saving %",
                  lift, round(score(top, lift), 12), crossing, grants(crossing),
                  round(score(crossing-1, lift), 15), round(score(crossing, lift), 15),
                  round(float(low), 6), round(float(high), 6),
                  round(float(100*(1-high/REFERENCE)), 6))
        for saving, n in budgets.items():
            ppm = bracket(lambda x: score(n, 1+D(x)/10**6) >= target, 0, 250_000)
            print("Saving %, jobs, sufficient lift, maximal years", saving, n,
                  1+D(ppm)/10**6, round(float(costs(n, ends)[1]), 6))
            if saving == 1 and stock == 12*RANK//25:
                for count in (309, 2500, 3500):
                    detection(count, 1+D(ppm)/10**6)
    detection(309, D("1.10"))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable exposure, pricing and delivery assertions")
    ctx.prec = 160
    with localcontext() as arithmetic:
        arithmetic.prec = 60
        calculate()
