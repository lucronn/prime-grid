"""Compare a single prepared quartic batch with the stock 9M and 11M Mersenne search."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from dataclasses import dataclass
from decimal import Decimal as D, localcontext
from json import loads
from math import exp, expm1, log, log1p
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

import mersenne_crossover_t4 as crossover
import mersenne_eleven_t4 as eleven
import mersenne_lane_integrated as lane
import mersenne_transform_schedule as mersenne
import prime_norm_window_wheel_quarticportfolio as portfolio

steps = portfolio.steps
pricing = portfolio.pricing
YEAR = portfolio.YEAR
M_DEBIT = float(portfolio.EXTRA_DEBIT)
Q_DEBIT = float(steps.DEBITS)
RESERVE = 100*YEAR
CPU_SECOND = .7898870832577813


def calibrations():
    race = eleven.RACE
    trials = loads((race/"broad-screen/cuda/summary.json").read_bytes(), parse_float=D)["trials"]
    short = sorted(float(sum(row["seconds"])/4096) for row in trials
                   if row["plan"] == "1:512:9:1K:101" and row["max_exp"] == mersenne.NINE)
    assert len(short) == 2

    def checked(folder, module, verify):
        path = race/folder/"report.json"
        assert eleven.digest(path) == module.REPORT_SHA256
        with redirect_stdout(None):
            return verify(loads(path.read_bytes()))

    data = checked("cuda-389151821-crossover", crossover, crossover.verify_crossover)
    long_rate = crossover.totals(data, 0, projected=True)*1.024/crossover.EXPONENT
    data = checked("cuda-389151821-eleven", eleven, eleven.verify_eleven)
    six_rate = eleven.cost(data, 0, full=True)*1024/eleven.EXPONENT
    data = checked("cuda-371326717-integrated", lane, lane.verify_lane)
    span = lane.totals(data, 0, projected=True, exponent=lane.EXPONENT,
                       visit=lane.VISIT, skip_checkpoint=True)
    lane_rate = span*1.024/lane.EXPONENT
    return [(short[1], long_rate), (short[1], six_rate), (short[1], lane_rate),
            (short[0], long_rate)]


def stock_cost(cap, seconds):
    return ((cap+1023)//1024 + 10 + 96*1033)*seconds + 4624


def replay(cap, seconds):
    return ((cap+1023)//1024 + 40 + 7680)*seconds + 11*196.405


class Ranking:
    """Prefix costs for one ordering by hazard per GPU second."""

    def __init__(self, p, hazard, short, long, target):
        self.target = target
        cut = p.searchsorted(mersenne.NINE, side="right")
        price = np.empty(len(p))
        for group, cap, seconds in ((slice(None, cut), mersenne.NINE, short),
                                    (slice(cut, None), mersenne.ELEVEN, long)):
            price[group] = 1.01*p[group]*seconds + stock_cost(cap, seconds)
        ratio = price/hazard
        order = np.argsort(ratio)
        self.ratio = ratio[order]
        self.exponents = p[order]
        self.hazard = np.r_[0., np.cumsum(hazard[order])]
        self.gpu = np.r_[0., np.cumsum(price[order])]
        self.small = np.r_[0, np.cumsum(order < cut)]
        # A proof always finishes under the next GPU test, even at the slower CPU rate.
        assert replay(mersenne.ELEVEN, 156.62/48) < price.min()
        limit = self.boundary(target)
        self.min_hazard = hazard[order[:limit]].min()
        assert self.hazard[limit] > target and self.hazard[-1] > target

    def boundary(self, required):
        return int(self.hazard.searchsorted(required))

    def cpu(self, k, rate):
        small = self.small[k]
        return small*replay(mersenne.NINE, rate)+(k-small)*replay(mersenne.ELEVEN, rate)

    def line(self, required, multiplier):
        k = self.ratio.searchsorted(multiplier)
        return self.gpu[k]+multiplier*(required-self.hazard[k])+RESERVE

    def dual(self, required, unit_price):
        # Any lambda <= the quartic cost per unit of hazard prices an unlimited
        # supply of such tests. The best multiplier stops at the M-only boundary.
        multiplier = min(unit_price, self.ratio[self.boundary(required)-1])
        return self.line(required, multiplier)

    def finish(self, k, scan, rate=CPU_SECOND):
        # CPU always prioritizes the latest proof. Screening can use every gap.
        drain = replay(mersenne.ELEVEN, rate)
        return max(self.gpu[k]+drain, scan+self.cpu(k, rate))


def quartic_inputs(fold):
    if fold:
        trials = ("c482413c252a411fa1fab7553fb4a1a4", "8c567783168c4477b5aad0c558a787f7")
        depths = {"single": (216, 220, 237, 239, 239, 241, 243, 244),
                  "fold": (216, 220, 236, 238, 240, 241, 243, 244)}
    else:
        trials = (pricing.SINGLE_SHORT, pricing.SINGLE_LONG)
        depths = {"single": pricing.SINGLE_DEPTHS}
    with redirect_stdout(None):
        short = pricing.observations(trials[0], False, single=not fold, fold=fold)[0]
        long = pricing.observations(trials[1], True, single=not fold, fold=fold)[0]
        costs = dict(pricing.prices([short, long]))
        original, _ = steps.emit.plans()
    floors = steps.opening.frontier.scores(original, steps.SHALLOW, steps.opening.PAIRS)
    for arm, key in depths.items():
        ticks, fixed, slot = costs[arm]
        full = steps.candidate(key, floors)
        total = steps.quote(full, costs[arm])[0]/steps.flow.YEAR
        assert all(x >= y for x, y in zip(full.scores, floors, strict=True))
        print(arm, "quartic years and scores", round(total, 5), *map(float, full.scores))
        matched = steps.candidate(key, (max(floors),)*3)
        matched_total = steps.quote(matched, costs[arm])[0]/steps.flow.YEAR
        print("Same-floor quartic slots and years", matched.count, round(matched_total, 5))
        yield arm, ticks/steps.flow.SECOND, float(fixed), float(slot), float(max(floors))


@dataclass
class Batch:
    end: int
    counts: tuple
    quota: int
    unit: float
    slope: float
    intercept: float

    def scan(self, ns):
        primes, generation = steps.service(244)
        return (generation+primes*(10_000+ns*4096*self.end))/1e9

    def score(self, n, rate=D(1)):
        # The shortened single release ends at this actual bin, even beyond bin one.
        depth = D(61)
        plan = [(depth, self.end, n, self.quota)]
        slots = [(n, self.quota, *self.counts)]
        results = [steps.queue.cost.verify(steps.SHALLOW, plan, rate=rate)[0]]
        with redirect_stdout(None):
            for level, count in zip((17, 18), self.counts, strict=True):
                if rate == 1:
                    results.append(steps.check.score(slots, level, [self.end], [depth]))
                else:
                    mean = D(".9")*level*count/depth
                    p = rate*depth*steps.check.EULER.exp()/(4*(steps.check.START+self.end*4096-1)+1)
                    loss = steps.check.rational_bound(mean, self.quota, -(1-p).ln(), D(100))[0]
                    results.append(1-(1-p)**n*(1+loss)-steps.DEBITS)
        return min(map(float, results))


def batches(target, rate, slot):
    raw = deep = 0
    for index, end in enumerate(steps.ENDS):
        raw += steps.CELLS[index][0]
        deep += steps.CELLS[index][1]
        quota = 92*153*raw//61_000
        assert 61*quota <= D("16.2")*deep
        _, first, _, other = steps.hazard(244, index)
        mean = D("15.3")*raw/61
        bounds = [steps.envelope(mean, quota, first)]
        for supply in (mean, D("16.2")*deep/61):
            bounds.append(steps.check.rational_bound(supply, quota, other, D(100))[0])
        # Use the smaller of the two nearly identical hazards with the largest
        # shortage multiplier. This upper envelope is valid for every slot count.
        unit = steps.SIZES[index]*rate + slot
        batch = Batch(end, (raw, deep), quota, unit, float(min(first, other)),
                      target+log1p(float(max(bounds))))
        pessimistic = 1-Q_DEBIT-(1+float(max(bounds)))*exp(-batch.slope*quota)
        assert abs(batch.score(quota)-pessimistic) < 1e-10
        yield batch


def choose(batch, ranking):
    """Round up at the integer slot count minimizing fractional elapsed time."""
    scan = batch.scan(1.6)
    drain = replay(mersenne.ELEVEN, CPU_SECOND)
    # Over the relevant prefixes the CPU branch including quartic work is
    # strictly increasing. The GPU branch is convex, so their max is unimodal.
    assert drain*batch.slope < batch.unit*ranking.min_hazard

    def fractional(n):
        z = batch.intercept-n*batch.slope
        k = ranking.boundary(z)
        weight = (z-ranking.hazard[k-1])/(ranking.hazard[k]-ranking.hazard[k-1])
        assert 0 <= weight <= 1
        gpu = ranking.gpu[k-1]*(1-weight)+ranking.gpu[k]*weight
        cpu = ranking.cpu(k-1, CPU_SECOND)*(1-weight)+ranking.cpu(k, CPU_SECOND)*weight
        return n*batch.unit+max(gpu+drain, cpu+scan)

    low, high = 1, min(batch.quota, int(batch.intercept/batch.slope))
    while low < high:
        mid = (low+high)//2
        if fractional(mid) <= fractional(mid+1):
            high = mid
        else:
            low = mid+1
    k = ranking.boundary(batch.intercept-low*batch.slope)
    whole = low*batch.unit+ranking.finish(k, scan)
    assert -1e-2 <= whole-fractional(low) <= ranking.gpu[k]-ranking.gpu[k-1]+1e-2
    return whole, low, k


def combined(q_score, hazard):
    return 1-(1-q_score-Q_DEBIT)*exp(-hazard)-Q_DEBIT-M_DEBIT


def monotone_check(ranking, batch, n, k, floor):
    # Recompute the chosen scores with the independent decimal implementations.
    # For a tiny allocation the cap on the exponential shortage may yield a
    # smaller requirement than the linear upper envelope used for selection.
    score = batch.score(n)
    target = log((1-score-Q_DEBIT)/(1-floor-M_DEBIT-Q_DEBIT))
    tight = ranking.boundary(target)
    assert 0 < tight <= k and ranking.hazard[tight-1] < target <= ranking.hazard[tight]
    scores = [combined(score, ranking.hazard[t])
              for t in (tight-1, tight)]
    assert scores[0] < floor <= scores[1]
    return tight, scores


def panel():
    """Time the two selected whole intervals on fresh paired inputs."""
    _, used = pricing.physical_panel("fold", True)
    samples, _ = steps.draw_samples({244}, (20270103117, 20270104117), used)
    controls = steps.queue.even.reference.SMALL
    visits = [(p, i) for p in samples for i in range(1 if p in controls else 3)]
    peaks = {}
    with TemporaryDirectory(prefix="quartic-exchange-") as directory:
        program = steps.queue.even.compile_binary(Path(directory), "dualtime")
        for end in (4, 7):
            data = ["1", str(end), *map(str, samples)]
            logs = steps.queue.even.read_output(program, data)
            high, hits = [], []
            for line, visit in zip(logs, visits, strict=True):
                tag, *values = line.split()
                p, i, count, scalar, whole, split = map(int, values)
                assert tag == "time" and (p, i) == visit and min(scalar, whole, split) > 0
                if p in controls:
                    assert count > 0
                    hits.append(count)
                else:
                    high.extend((whole, split))
            budget = 10_000+1.6*4096*end
            print("CPU bins, lists, controls, maximum ns, over budget", end,
                  len(visits), hits, max(high), sum(t > budget for t in high), "of", len(high))
            peaks[end] = max(high)/(4096*end)
    return peaks


def prefix_bound(ranking, threshold, m, cheapest, rate):
    """Lower-bound any truncation in the previous eight-release order."""
    prices = (ranking.ratio[m-1], cheapest)
    intercepts = [ranking.line(threshold, price) for price in prices]
    joint = (intercepts[0]-intercepts[1])/(prices[0]-prices[1])
    parts = list(steps.split(pricing.SINGLE_DEPTHS))
    slots = [part.rows[0][2] for part in parts]
    assert len(slots) == 8
    slots[-1] = 228_007
    assert sum(slots) == 2_182_725
    h = cost = 0.
    best = float("inf")
    for size, key, n in zip(steps.SIZES, pricing.SINGLE_DEPTHS, slots, strict=True):
        unit = -log1p(-(key/4)*1.781072425/(size+2))
        for take in (0, n, min(n, max(0, (joint-h)/unit))):
            remaining = max(b-lam*(h+take*unit) for b, lam in zip(intercepts, prices, strict=True))
            best = min(best, cost+take*size*rate+remaining)
        h += n*unit
        cost += n*size*rate
    return best


def gates(ranking, target, cheapest, stock):
    # Bisection on the idealized price. A cost above the threshold fails
    # even with unlimited supply of the new method.
    results = []
    for saving in (.05, .10, .50):
        budget = (1-saving)*stock
        lo, hi = 0., cheapest
        assert ranking.dual(target, lo) <= budget < ranking.dual(target, hi)
        for _ in range(52):
            mid = (lo+hi)/2
            if ranking.dual(target, mid) > budget:
                hi = mid
            else:
                lo = mid
        results.append(round(cheapest/hi, 6))
    return results


def selection_limits(p, ranking, short, long, target, stock):
    """Optimistic budgets for a selector that can use arbitrary free information."""
    # Cost is increasing within each plan. Check the jump before using exponent order.
    cut = p.searchsorted(mersenne.NINE, side="right")
    assert long >= short and p[cut-1] < p[cut]
    cost = np.empty(len(p))
    cost[:cut] = p[:cut]*1.01*short+stock_cost(mersenne.NINE, short)
    cost[cut:] = p[cut:]*1.01*long+stock_cost(mersenne.ELEVEN, long)
    assert (np.diff(cost) > 0).all()
    np.cumsum(cost, out=cost)
    total = ranking.hazard[-1]
    print("Pool hazard, required event recall, independent hazard recall",
          total, expm1(-target)/expm1(-total), target/total)
    for saved in (.1, .5, .9, .99):
        available = stock*(1-saved)-RESERVE
        k = int(ranking.gpu.searchsorted(available, side="right"))-1
        fraction = (available-ranking.gpu[k])/(ranking.gpu[k+1]-ranking.gpu[k])
        best = ranking.hazard[k]+fraction*(ranking.hazard[k+1]-ranking.hazard[k])
        limit = int(cost.searchsorted(available, side="right"))
        assert k <= limit and 0 <= fraction < 1
        print("Saved, most tests, maximum pool fraction, best prior chance, hazard lift",
              saved, limit, limit/len(p), -expm1(-best), target/best)


def compare(ranking, arm, rate, fixed, slot, floor, peaks):
    print("Quartic arm", arm)
    only = -log(1-floor-M_DEBIT)
    both = -log(1-floor-M_DEBIT-Q_DEBIT)
    choices = list(batches(both, rate, slot))
    assert max(row.intercept for row in choices) <= ranking.target
    m = ranking.boundary(only)
    stock = ranking.finish(m, 0)+RESERVE
    assert -expm1(-ranking.hazard[m-1])-M_DEBIT < floor <= -expm1(-ranking.hazard[m])-M_DEBIT
    print("M-only count, 9M, final p, maximum p, score, years", m, ranking.small[m],
          ranking.exponents[m-1], ranking.exponents[:m].max(),
          -expm1(-ranking.hazard[m])-M_DEBIT, stock/YEAR)
    ceiling = -log1p(-61*1.781072425/332_192_809)
    cheapest = rate*332_192_807/ceiling
    ideal = ranking.dual(both, cheapest)
    print("M-only fractional, ideal mixed years, maximum saving %",
          ranking.dual(only, float("inf"))/YEAR, ideal/YEAR, 100*(1-ideal/stock))
    print("Previous eight-release prefix floor", prefix_bound(ranking, both, m, cheapest, rate)/YEAR)
    for target in (both, only):
        print("Required efficiency factors for 5, 10, 50%, target", target,
              gates(ranking, target, cheapest, stock))
    offers = []
    for batch in choices:
        _, n, k = choose(batch, ranking)
        k, scores = monotone_check(ranking, batch, n, k, floor)
        price = n*batch.unit+ranking.finish(k, batch.scan(1.6))+RESERVE+fixed
        offers.append((price, batch, n, k, scores))
    print("Batch ends and elapsed years", [(b.end, round(float(years)/YEAR, 2))
                                          for years, b, _, _, _ in offers])
    elapsed, batch, n, k, scores = min(offers, key=lambda x:x[0])
    assert ideal <= elapsed
    print("Best end, Q slots, M slots, 9M, boundary, maximum", batch.end, n, k,
          ranking.small[k], ranking.exponents[k-1], ranking.exponents[:k].max())
    print("One less M score, achieved, all-M 99%, mixed 99%", *scores,
          -expm1(-.99*ranking.hazard[m])-M_DEBIT,
          combined(batch.score(n, D(".99")), .99*ranking.hazard[k]))
    print("GPU M, CPU verification, CPU scan, Q GPU years", ranking.gpu[k]/YEAR,
          ranking.cpu(k, CPU_SECOND)/YEAR, batch.scan(1.6)/YEAR, n*batch.unit/YEAR)
    for ns, cpu in ((1.6, CPU_SECOND), (2, CPU_SECOND), (1.6, 156.62/48), (2, 156.62/48)):
        control = ranking.finish(m, 0, cpu)+RESERVE
        result = ranking.finish(k, batch.scan(ns), cpu)+n*batch.unit+RESERVE+fixed
        print("Phase ns, CPU rate, mixed years, saved %, ratio", ns, round(cpu, 6),
              result/YEAR, 100*(1-result/control), control/result)
    if batch.end == 7:
        for _, b, count, tests, intervals in offers:
            if b.end not in peaks:
                continue
            print("Frozen endpoint, Q, M, boundary scores", b.end, count, tests, *intervals)
            for cpu in (CPU_SECOND, 156.62/48):
                base = count*b.unit+RESERVE+fixed
                bills = [(base+ranking.finish(tests, b.scan(ns), cpu))/YEAR
                         for ns in (1.6, 2, peaks[b.end])]
                print("CPU, nominal, 2ns, peak+setup", cpu, *bills)
    return min(stock, elapsed)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--fold", action="store_true", help="compare the later matched single and fold trials")
    options = parser.parse_args()
    p, hazard, remaining = mersenne.inventory()
    stop = p.searchsorted(mersenne.ELEVEN, side="right")
    assert stop == 2_328_340
    del remaining
    p, hazard = p[:stop], hazard[:stop]
    prices = list(quartic_inputs(options.fold))
    _, rate, _, slot, floor = prices[0]
    only = -log(1-floor-M_DEBIT)
    both = -log(1-floor-M_DEBIT-Q_DEBIT)
    target = max(row.intercept for row in batches(both, rate, slot))
    peaks = panel()
    for short, long in calibrations():
        print("Checked rates, ms", short*1000, long*1000)
        ranking = Ranking(p, hazard, short, long, target)
        stock = ranking.finish(ranking.boundary(only), 0)+RESERVE
        selection_limits(p, ranking, short, long, only, stock)
        elapsed = [compare(ranking, *price, peaks) for price in prices]
        if options.fold:
            print("With all-M option, matched saving %", 100*(1-elapsed[1]/elapsed[0]))
        del ranking


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    with localcontext() as context:
        context.prec = 60
        main()
