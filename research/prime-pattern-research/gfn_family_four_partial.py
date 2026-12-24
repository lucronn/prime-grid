"""Upper bound the economic benefit of screening only a fixed fourth-power subgrid."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from math import floor
from pathlib import Path

from flint import arb, ctx
import numpy as np

import gfn_family_four_prune_price as pooled
from gfn_family_four_after import PREFIX
from gfn_family_four_marginal import BASE, YEAR, decimal


height = pooled.height
depth = pooled.roots.depth
check = height.check
order = pooled.order
COUNT = 199
MEAN = 1_480_909
VAR = F("0.874093")
QUOTAS = {D(1): 1_548_506, D(".99"): 1_564_158}
BASE_WINDOWS = depth.windows_at(BASE)


def small_checks():
    """Compare actual substitutions with the loss bound, including overflow."""
    cases = 0
    for prices in ((1, 3, 3, 5, 8, 9), (1, 1, 2, 9, 9, 9)):
        for flags in product((0, 1), repeat=len(prices)):
            for k in range(1, len(prices)+1):
                for chosen in combinations(range(len(prices)), k):
                    gap = sum(prices[i] for i in chosen)-sum(prices[:k])
                    for b in (1, 4, 12):
                        loss = gap+b*sum(flags[i] for i in chosen)
                        for j, outside in enumerate(prices):
                            charge = sum(min(b, outside-prices[i])*flags[i] for i in range(j))
                            assert loss >= charge-b*max(j-k, 0)
                            cases += 1
    print("Small exchange inequalities", cases)


def census(paths):
    live = order.load(paths[0], "<u8", order.REFERENCE[40][2])
    streams = [order.load(path, "<u4", digest)
               for path, digest in zip(paths[1:], order.RANKS, strict=True)]
    with redirect_stdout(None):
        x, y, keep = pooled.prune.choose(live)
        classes, samples, hazard, variance, fees = order.prepare(paths)
        _, rows, slopes = pooled.margin.costs(classes, samples, hazard, variance)
    assert len(x) == len(y) == 2448 and sha256(live[keep]).hexdigest() == pooled.RETAINED
    axes = [np.array(list(axis), dtype="<u8") for axis in (x, y)]
    assert np.array_equal(keep, pooled.prune.enumerate_mask(*axes, live))
    labels = pooled.labels_for(live, rows)
    assert sha256(np.argsort(labels, kind="stable").astype("<i4")).hexdigest() == (
        "ae1834d7bcc8e4101c18841e2f77bd9535d5763319545fd333534c5317bead8c")
    prices = [price+(height.RATE-height.primary.RATIO)*slopes[key] for price, key, _ in rows]
    ranked = check.ranked_classes({key: n for _, key, n in rows}, decimal(height.RATE))
    for cost, (_, key, _), (alt, other) in zip(prices, rows, ranked, strict=True):
        assert key == other and abs(decimal(cost)-alt) < D("1e-40")
    assert all(x < y for x, y in zip(prices, prices[1:]))
    assert sum(n for _, _, n in rows[:COUNT]) == PREFIX
    assert variance < VAR and check.audit.variance_rate() < decimal(VAR)
    # Reuse the upper envelope from the frozen zero-hit experiment at the base depth.
    mean = PREFIX*(arb(62159)/131072+(arb(36)/(2*131072)).sqrt())
    assert mean < MEAN and mean > MEAN-1
    with redirect_stdout(None):
        n, hits = pooled.totals(~keep, live, labels, classes, rows, streams)
    print("Omitted and compatible draws by stream", n.sum(), *((~keep[s]).sum() for s in streams))
    counts = n[:COUNT], hits[:COUNT]
    print("Omitted in first 199 classes and pooled hits", *(v.sum() for v in counts))
    risk = (41*COUNT+1)*arb(-36).exp()
    assert risk < arb("1.893e-12")
    floors = survival(*counts)
    print("Omitted survival mean floors at 50, 100, 150, 199", *(floors[i-1] for i in (50, 100, 150, COUNT)))
    outside_sizes = [n for _, _, n in rows[COUNT:]]
    return prices, floors, fees, endpoints(live, rows, labels), counts, outside_sizes


def survival(sizes, draws):
    """Combine the archived sign samples with their original proposal denominator."""
    sizes, draws = sizes.cumsum(), draws.cumsum()
    floors = []
    best = 0
    coef = arb(45*65536*height.POPULATION)/(65535*pooled.PROPOSALS)
    for size, h in zip(map(int, sizes), map(int, draws), strict=True):
        if size:
            bound = size*(-coef*pooled.limit(h)/size).exp()
            floor_value = int(bound.floor().unique_fmpz())
        else:
            floor_value = 0
        assert floor_value == height.independent.short_floor(size, h, proposals=pooled.PROPOSALS)
        best = max(best, floor_value)
        floors.append(best)
    return floors


def hazard(windows, density):
    # Treat the nominal terminal formula as the probability model for this sensitivity.
    rate, ppm = height.sign_multiplier(windows, True)
    bits = height.heights.MENU.grid.BITS(4*windows)
    p = density*height.heights.SCREEN.PROBABILITY*rate*bits
    log_bits = arb(windows << 46).log()/arb(2).log()
    exact = (arb(str(density))*arb("1.7810724179901979")*(10**6-ppm)*log_bits
             / (10**6*height.heights.H))
    assert abs(exact-arb(str(p))) < arb("1e-40")
    return -(1-exact).log(), -(1-p).ln()


def fraction_saved(windows, density, quota):
    a, x = hazard(BASE_WINDOWS, density)
    b, y = hazard(windows, density)
    gain = 1-a/b
    # Round the allowable saving up in favor of the extension.
    scale = 10**15
    upper = int((gain*scale).ceil().unique_fmpz())
    assert (upper-1)*y < scale*(y-x) < upper*y
    fraction = F(upper, scale)
    jobs = floor(fraction*quota)
    assert jobs < gain*quota < jobs+1
    assert (quota-jobs-1)*y < quota*x < (quota-jobs)*y
    return fraction, jobs


def value_per_job(quota, limit, highest, fees):
    """Every drop of d jobs saves at most C d, including grant and rounding changes."""
    quote = check.quote(BASE_WINDOWS, D(0), decimal(height.RATE), lambda _: 0)
    base = quote(quota)
    worst = F(0)
    for d in range(1, limit+1):
        extra = F(base-quote(quota-d))
        worst = max(worst, (extra+1000)/d)
    # Cross-check the endpoints, first drop and midpoint against the original fee builder.
    def cost(n):
        fixed, _ = height.primary.base_fees(n, BASE_WINDOWS, fees)
        change = height.primary.square.PREMIUM*height.primary.SPAN*height.primary.square.menu.MIXED
        return fixed+order.SORT+(height.RATE-1)*change*height.primary.grants(n)

    for d in (0, 1, limit//2, limit):
        n = quota-d
        assert height.primary.grants(n) == check.retry_count(n)
        assert abs(decimal(cost(n))-quote(n)) < D("1e-25")
    return highest+worst+F(1, 1000)


def lost(prices, floors, bonus):
    weights = [min(bonus, prices[COUNT]-p) for p in prices[:COUNT]]
    return weighted_sum(weights, floors)


def efficiency_checks():
    """Enumerate different hazards, arbitrary ties, extensions and substitute costs."""
    costs = (5, 8, 12, 17, 18)
    cases = 0
    for rates in product((2, 3), repeat=len(costs)):
        order_by_rate = sorted(range(len(costs)), key=lambda i: F(costs[i], rates[i]))
        for quota in range(1, len(costs)+1):
            baseline = order_by_rate[:quota]
            total = sum(rates[i] for i in baseline)
            charge = sum(costs[i] for i in baseline)
            last = baseline[-1]
            for flags in product((0, 1), repeat=len(costs)):
                # Scale hazards by three. A retained position gets four thirds.
                penalty = sum(min(rates[i]*costs[last], 4*(rates[i]*costs[last]-costs[i]*rates[last]))
                              for i in baseline if flags[i])
                for k in range(1, quota+1):
                    for chosen in combinations(range(len(costs)), k):
                        after = sum(rates[i]*(4-flags[i]) for i in chosen)
                        if after < 3*total:
                            continue
                        saved = charge-sum(costs[i] for i in chosen)
                        assert 4*saved*rates[last] <= costs[last]*total-penalty
                        cases += 1
    print("Unequal-rate exchange checks", cases)


def endpoints(live, rows, labels):
    """Extrema of the actual bit length for every unmodified class."""
    first = np.full(len(rows), len(live), dtype=np.int32)
    last = np.full(len(rows), -1, dtype=np.int32)
    ranks = np.arange(len(live), dtype=np.int32)
    np.minimum.at(first, labels, ranks)
    np.maximum.at(last, labels, ranks)
    assert np.all(first <= last)

    def bits(z):
        length = height.heights.height(z)+1
        exact = (D(2)+4*D(int(z)).ln()/D(2).ln())*2**21
        assert length-1 < exact < length
        return length

    intervals = [(bits(live[i]), bits(live[j])) for i, j in zip(first, last, strict=True)]
    assert all(lo <= hi <= key[1]+39 for (lo, hi), (_, key, _) in zip(intervals, rows, strict=True))
    assert min(x for x, _ in intervals) == 332_193_014
    assert max(y for _, y in intervals) == 333_190_974
    return intervals


def sorted_loss(costs, lower, counts, gain, threshold, excess):
    weights = []
    for rate, cost in zip(lower[:COUNT], costs[:COUNT], strict=True):
        value = threshold*rate
        weights.append(max(0, min(gain*value, value-cost)))
    permutation = sorted(range(COUNT), key=weights.__getitem__, reverse=True)
    ordered = [weights[i] for i in permutation]
    revised = survival(*(column[permutation] for column in counts))
    maximum = sum(w*int(n) for w, n in zip(weights, counts[0], strict=True))
    return weights, weighted_sum(ordered, revised)-excess*maximum


def height_report(prices, floors, fees, intervals, counts, outside_sizes, density, quota):
    reference = hazard(BASE_WINDOWS, density)[0]
    scale = 10**15

    def relative(windows, length):
        windows_bits = arb(windows << 46).log()/arb(2).log()
        _, ppm = height.sign_multiplier(windows, True)
        p = arb(str(density))*arb("1.7810724179901979")*(10**6-ppm)*windows_bits/(10**6*length)
        return -(1-p).log()/reference

    def upward(x):
        return F(int((x*scale).ceil().unique_fmpz()), scale)

    def downward(x):
        return F(int((x*scale).floor().unique_fmpz()), scale)

    lower = [downward(relative(BASE_WINDOWS, hi)) for _, hi in intervals]
    upper = [upward(relative(BASE_WINDOWS, lo)) for lo, _ in intervals]
    shortest = min(lo for lo, _ in intervals)
    largest = relative(BASE_WINDOWS, shortest)
    last = relative(depth.windows_at(height.LAST), shortest)
    limit = floor(quota*(1-min(lower)/upward(last)))
    assert 0 < limit < 17000
    unit = value_per_job(quota, limit, prices[-1], fees)
    costs = [price+unit-prices[-1] for price in prices]
    ratios = [cost/rate for cost, rate in zip(costs[COUNT:], upper[COUNT:], strict=True)]
    outside = min(ratios)
    variance = VAR*PREFIX
    excess = variance/(variance+(quota-MEAN)**2)
    extra = 0
    for threshold, size in sorted(zip(ratios, outside_sizes, strict=True)):
        if extra+size > quota-MEAN-12_000:
            break
        extra += size
    assert extra == sum(n for ratio, n in zip(ratios, outside_sizes, strict=True) if ratio < threshold)
    tail = variance/(variance+(quota-MEAN-extra)**2)
    print("Height yield, max drops checked, overflow probability cap", density, limit, round(float(excess), 9))
    print("Additional positions, excess bound", extra, round(float(tail), 9))
    print("Bits, original gap, two loss equivalents, ceiling years, fee years, gap years, by-key gap, tie % drop")
    for tick in range(BASE+1, height.LAST+1):
        windows = depth.windows_at(tick)
        proposed = relative(windows, shortest)
        assert largest < proposed and (tick == height.LAST or proposed < last)
        gain = upward(1-largest/proposed)
        assert 0 < gain < F(1, 100)
        weights, sharper = sorted_loss(costs, lower, counts, gain, outside, excess)
        # The running minimum is the largest nonincreasing minorant.
        for j in range(1, COUNT):
            weights[j] = min(weights[j], weights[j-1])
        penalty = weighted_sum(weights, floors)-excess*PREFIX*weights[0]
        assert penalty > 0
        gross = gain*quota*unit*max(upper)/min(lower)+1000
        original = gross-penalty
        penalty = max(penalty, sharper)
        _, allowance = sorted_loss(costs, lower, counts, gain, threshold, tail)
        details = [round(float(value/unit), 4) for value in (penalty, allowance)]
        summary(windows, tick, gross-max(penalty, allowance), details, original)


def weighted_sum(weights, floors):
    assert all(a >= b >= 0 for a, b in zip(weights, weights[1:]))
    total = sum((a-b)*f for a, b, f in zip(weights, [*weights[1:], 0], floors, strict=True))
    assert total == sum(w*(n-prev) for w, n, prev in zip(weights, floors, [0]+floors[:-1], strict=True))
    return total


def summary(windows, tick, ceiling, details, previous=None):
    timed = (windows-BASE_WINDOWS)*depth.RAW_MS*depth.RESERVE
    setup = depth.screen(windows)-depth.screen(BASE_WINDOWS)-timed
    assert setup > 0
    batches = (windows-depth.EARLY+63)//64 - (BASE_WINDOWS-depth.EARLY+63)//64
    assert setup == batches*F("353.919623")*F("1.1880153")
    assert timed == (windows-BASE_WINDOWS)*F("109.9594984375")*F("1.1880153")
    tie = (ceiling-setup)/timed
    cost = setup+timed*pooled.M4
    by_keys = setup+timed*F(2448, 2675)
    if previous is not None:
        details.insert(0, round(decimal((cost-previous)/YEAR), 6))
    eps = F(1, 10**12)
    assert setup+timed*(tie-eps) < ceiling < setup+timed*(tie+eps)
    print(tick/16, *details, *(round(decimal(x/YEAR), 6)
                              for x in (ceiling, cost, cost-ceiling, by_keys-ceiling)),
          round(decimal(100*(1-tie)), 6))


def report(prices, floors, fees, density, quota):
    menu = [(tick, depth.windows_at(tick)) for tick in range(BASE+1, height.LAST+1)]
    cap = fraction_saved(menu[-1][1], density, quota)[1]
    unit = value_per_job(quota, cap, prices[-1], fees)
    print("Yield, quota, max avoided, T4-days per job ceiling", density, quota, cap,
          round(decimal(unit/86_400_000), 9))
    print("Bits, d, overflow, forgone equivalents, ceiling years, fee years, gap years, by-key gap, tie % drop")
    for tick, windows in menu:
        fraction, d = fraction_saved(windows, density, quota)
        assert d <= cap
        bonus = unit*fraction
        overflow = VAR*PREFIX/(4*(quota-d-MEAN))
        penalty = lost(prices, floors, bonus)-bonus*overflow
        assert penalty > 0 and quota-d > MEAN
        ceiling = min(unit*d, bonus*quota-penalty)
        summary(windows, tick, ceiling, [d, round(float(overflow), 4), round(float(penalty/unit), 4)])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all price and inventory checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("paths", type=Path, nargs=3, help="Public live list and two public rank streams")
    with ctx.workprec(224), localcontext(prec=70):
        small_checks()
        efficiency_checks()
        prices, floors, fees, intervals, counts, outside_sizes = census(parser.parse_args().paths)
        for density, quota in QUOTAS.items():
            report(prices, floors, fees, density, quota)
            height_report(prices, floors, fees, intervals, counts, outside_sizes, density, quota)
