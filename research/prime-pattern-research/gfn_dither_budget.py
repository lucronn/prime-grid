"""Transfer calibrated step savings to the frozen list and a shortened prefix."""

from contextlib import redirect_stdout
from dataclasses import dataclass
from decimal import Decimal as D, localcontext
from itertools import product

import numpy as np

import gfn_cost_order as aggregate
import gfn_dither_results as device
import gfn_doubled_order as grid
import gfn_height_gain as height
import gfn_prefix_recovery as recovery
import gfn_prime_dependence as models
import gfn_survival_product as units
import gfn_valuation_order as order
from gfn_bases import FLOOR, YEAR, archived_rates


LIFT = D("1e-19")
BUFFER = 40000


@dataclass(frozen=True)
class Transfer:
    minimum: D
    unit: D
    premium: D
    ratio: D
    base_gain: D
    shift_loss: D

    def cell(self, b, a, count):
        cost = self.minimum+self.unit*b
        gain = self.base_gain-self.shift_loss*a+self.ratio*max(0, self.unit*(b-1)-self.premium*a)
        assert 0 < gain < cost
        return cost, gain, a, b, count

    def coefficients(self):
        constant = self.ratio*(self.minimum+self.unit)-self.base_gain
        valuation = self.shift_loss+self.ratio*self.premium
        assert constant > 0 and valuation > 0
        return constant, valuation


def fractional(cells, budget):
    """Maximize the revised bill over a fractional subset under the old budget."""
    remaining = budget
    cost_after = count = D(0)
    for cost, gain, a, b, size in cells:
        take = min(remaining/cost, size)
        count += take
        cost_after += take*(cost-gain)
        if remaining <= cost*size:
            ratio = gain/cost
            bonus = sum(n*max(0, ratio*c-g) for c, g, _, _, n in cells)
            dual = (1-ratio)*budget+bonus
            assert abs(cost_after-dual) < D("1e-35")
            return dual, count, (a, b, round(take, 6), size)
        remaining -= size*cost
    raise ValueError("the shallow population did not fill the relaxation")


def controls():
    """Enumerate every eligible subset and quota on a small binned list."""
    rule = Transfer(D(100), D(2), D(20), D(".61"), D(60), D(6))
    cells = [rule.cell(b, a, 1) for b, a in (
        (1, 0), (7, 0), (11, 1), (22, 2), (30, 3), (41, 4), (52, 5), (61, 6))]
    fractional_order = sorted(cells, key=lambda item: item[1]/item[0])
    constant, weight = rule.coefficients()
    minimum = rule.minimum-rule.base_gain
    checks = clipped = misses = 0
    for flags in product((0, 1), repeat=len(cells)):
        live = [cell for cell, take in zip(cells, flags, strict=True) if take]
        counts = [sum(b*rule.unit < j*rule.premium for _, _, _, b, _ in live)
                  for j in range(1, 7)]
        for n in range(1, len(cells)+1):
            selected = live[:n]
            budget = sum((item[0] for item in selected), D(0))
            after = sum(c-g for c, g, _, _, _ in selected)
            assert after <= fractional(fractional_order, budget)[0]+D("1e-40")
            assert sum(item[2] for item in selected) <= sum(max(0, n-s) for s in counts)
            targets = [min(n, j) for j in range(1, 7)]
            cap = (1-rule.ratio)*budget+constant*n+weight*sum(n-t for t in targets)
            misses += after > cap
            k = len(selected)
            while after > cap+minimum:
                k -= 1
                after -= selected[k][0]-selected[k][1]
            loss = sum(max(0, t-s) for t, s in zip(targets, counts, strict=True))
            assert (len(selected)-k)*minimum <= weight*loss
            clipped += k < len(selected)
            checks += 1
    assert clipped and misses
    print("Finite cases, positive trims, failures without coverage", checks, clipped, misses)


def transfer(menu, rates, phase):
    mixed, plain = rates
    alpha, beta = (old-new for old, new in zip(rates, phase, strict=True))
    assert 0 < beta < plain and 0 < alpha < mixed < plain
    base = alpha*device.MIN_STEPS-(alpha-beta)*grid.PLAIN
    return Transfer(menu.minimum, menu.increment, grid.L*(plain-mixed),
                    alpha/mixed, base, grid.L*(alpha-beta))


def population(values, bins, rule, *, subset=False):
    a = np.bitwise_count((values & -values)-1).astype(np.int32)
    radix = len(aggregate.VAL_COUNTS)
    histogram = np.bincount(a, minlength=radix)
    if subset:
        assert len(values) < grid.LIVE and np.all(histogram <= aggregate.VAL_COUNTS)
    else:
        assert histogram.tolist() == aggregate.VAL_COUNTS
    counts = np.bincount(radix*bins.astype(np.int32)+a)
    cells = []
    for code in np.flatnonzero(counts):
        b, valuation = divmod(int(code), radix)
        cells.append(rule.cell(b, valuation, int(counts[code])))
    assert sum(item[4] for item in cells) == len(values)
    assert len(cells) <= 7071 if subset else len(cells) == 7071
    cells.sort(key=lambda item: item[1]/item[0])
    prefixes = np.bincount(bins).cumsum()
    sizes = []
    for j in range(1, radix):
        last = int((j*rule.premium/rule.unit).to_integral_value(rounding="ROUND_CEILING"))-1
        assert last*rule.unit < j*rule.premium <= (last+1)*rule.unit
        sizes.append(int(prefixes[min(last, len(prefixes)-1)]))
    return cells, sizes


def trimmed(rule, sizes, n, budget):
    constant, weight = rule.coefficients()
    minimum = rule.minimum-rule.base_gain
    allowance = minimum/weight
    short = D(0)
    for size in sizes:
        mean = models.ALPHA*size
        target = min(n, max(0, mean-BUFFER))
        allowance += n-target
        short += order.hinge(target, mean, models.VARIANCE)
    limit = (1-rule.ratio)*budget+constant*n+weight*allowance
    return limit, weight*short/minimum, allowance


def layer_controls():
    checks = 0
    for length in range(7):
        # States 0,1 are discarded/live low entries, 2,3 discarded/live high.
        for prefix in product(range(4), repeat=length):
            high = sum(state >= 2 for state in prefix)
            low_live = prefix.count(1)
            survivors = [s == 3 for s in prefix if s % 2]
            for n in range(1, 8):
                selected = (survivors+[True]*n)[:n]
                assert sum(selected) <= max(high, n-low_live)
                checks += 1
    print("Mixed-prefix configurations", checks)


def layer_choices(rule, cells, sizes):
    """Possible mean floors for the low part of every enlarged prefix."""
    counts = np.zeros((max(c[3] for c in cells)+1, len(sizes)+1), dtype=np.int64)
    for _, _, a, b, size in cells:
        counts[b, a] = size
    counts = counts.cumsum(axis=0)
    total = counts.sum(axis=1)
    exposure = D(".520")*D("1.901667")
    alternatives = []
    for j, base in enumerate(sizes[:4], 1):
        low = counts[:, :j].sum(axis=1)
        options = []
        for b in range(int(j*rule.premium/rule.unit), len(counts)):
            high = int(total[b]-low[b])
            if high > 1700000:
                break
            size = int(low[b])
            assert size >= base > 0
            direct = models.ALPHA*base+height.BETA*(size-base)
            jensen = size*(-exposure*int(total[b])/size-D(1)/510).exp()
            options.append((max(direct, jensen), high, b))
        alternatives.append(options)
    return alternatives


def layer_targets(sizes, alternatives, n):
    assert n < 1700000
    allowance = D(0)
    short = D(0)
    cutoffs = []
    for j, size in enumerate(sizes):
        mean = models.ALPHA*size
        target = min(n, max(0, mean-4000))
        if j < len(alternatives):
            target, mean, cutoff = max(
                (max(0, min(n-high, floor-4000)), floor, b)
                for floor, high, b in alternatives[j])
            cutoffs.append(cutoff)
        allowance += n-target
        short += order.hinge(target, mean, D(1))
    return allowance, short, cutoffs


def layer_cap(rule, sizes, alternatives, n, budget):
    constant, weight = rule.coefficients()
    minimum = rule.minimum-rule.base_gain
    allowance, short, cutoffs = layer_targets(sizes, alternatives, n)
    limit = (1-rule.ratio)*budget+constant*n+weight*allowance+minimum
    return limit, weight*short/minimum, cutoffs


def compare(label, rate, rates, rule, menu, cells, sizes, alternatives, census, fees):
    retry, fixed, generic, terminal, mixed_discount, refresh = fees
    jobs, retries, floor_budget, display = device.PLANS[label]
    law = models.sign_law(rate)
    p = models.prime_rate(rate)
    terms = height.height_terms(p, rates[0])
    mean = models.ALPHA*grid.LIVE

    def score(n):
        budget, lost, _ = menu.charge(n, law)
        fill = 1-(lost+order.hinge(n, mean, models.VARIANCE))/n
        profile, _, best = height.profile(menu, n, budget, census, 222 if rate == 1 else 223)
        gain = height.bonus(n, p, profile, terms, best[0], rule.premium, rates[0])
        gross = (1-(1-p)**n)*fill+gain
        plan = recovery.PAIRED
        caps = recovery.capacities(n, plan)
        delivered, _ = recovery.delivery(n, p, fill, gross, plan, caps)
        base = delivered-recovery.RESIDUAL-models.TAIL-LIFT
        return base, budget, caps, fill, gross

    prior, prior_budget = score(jobs-1)[:2]
    original, budget, caps, fill, gross = score(jobs)
    shortest = p*height.HEIGHT/height.MINIMUM
    new_limit, drops, valuation = trimmed(rule, sizes, jobs, budget)
    at = original-shortest*drops
    before = prior-shortest*trimmed(rule, sizes, jobs-1, prior_budget)[1]
    layered, omitted, cuts = layer_cap(rule, sizes, alternatives, jobs, budget)
    layer_score = original-shortest*omitted
    layer_before = prior-shortest*layer_cap(rule, sizes, alternatives, jobs-1, prior_budget)[1]
    assert before <= prior < FLOOR <= at <= original
    assert layer_before < FLOOR <= layer_score and new_limit-layered > 15*YEAR
    print(label, "enlarged cutoffs, limit, expected omissions, before/at",
          cuts, round(layered, 6), round(omitted, 10), round(layer_before, 14), round(layer_score, 14))
    # Replay both sides of the independently calculated incident limits.
    last = 81 if rate == 1 else 44
    for ppm in (last, last+1):
        scale = 1+D(ppm)/1_000_000
        delivered, _ = recovery.delivery(jobs, p, fill, gross, recovery.PAIRED, caps, scale)
        revised = delivered-recovery.RESIDUAL-models.TAIL-LIFT-shortest*omitted
        assert (revised >= FLOOR) == (ppm == last)
        print("Incident mean increment in ppm, score", ppm, round(revised, 15))
    assert int(budget) == floor_budget and retries == caps[0]
    fixed += 2*(recovery.PAIRED.pairs-grid.SLOTS)*generic
    total = budget+order.ORDER_FEE+fixed+retry*retries
    total -= D("1.05")*(3*terminal*(retries-recovery.TERMINAL)+mixed_discount*(retries-caps[1]))
    reference = total/YEAR+aggregate.SCREEN
    assert round(reference, 2) == display
    print(label, "reference, budget, adjacent trimmed scores, margin",
          round(reference, 9), round(budget, 6), round(before, 14), round(at, 14), float(at-FLOOR))
    print("Valuation allowance, expected drops, probability debit, new cap",
          round(valuation, 7), round(drops, 10), float(original-at), round(new_limit, 6))

    envelope, count, pivot = fractional(cells, budget)
    assert count < jobs
    print("Fractional jobs and cutoff", round(count, 7), pivot)
    slope = (rule.base_gain-3*rule.shift_loss)/(rule.minimum+rule.unit+3*rule.premium)
    assert 0 < slope < rule.ratio
    excess = sum((a-3)*size for a, size in enumerate(aggregate.VAL_COUNTS) if a > 3)
    analytic = (1-slope)*budget+(rule.shift_loss+slope*rule.premium)*excess
    assert envelope <= analytic
    intervals = 318*jobs+D("1.05")*retries
    refresh_bill = intervals*683*refresh/1000
    per_ms = intervals*684/(1000*YEAR)
    # The old transfer used the smaller of the two per-step gains.
    plain_gain = rule.ratio*rates[0]-rule.shift_loss/grid.L
    old = budget*(1-device.MIN_STEPS*plain_gain/device.MAX_JOB)
    assert old-analytic > 600*YEAR and envelope-new_limit > 20*YEAR
    for name, cap in (("uniform", old), ("analytic", analytic), ("fractional", envelope),
                      ("trimmed", new_limit), ("layered", layered)):
        saved = (budget-cap-refresh_bill)/YEAR
        years = reference-saved
        print(name, "net, total, +100ms, %, speedup, ms until break-even",
              *(round(v, 8) for v in (saved, years, years+100*per_ms, 100*saved/reference,
                                      reference/years, saved/per_ms)))
    print("Additional savings vs uniform and fractional", round((old-new_limit)/YEAR, 8),
          round((envelope-new_limit)/YEAR, 8))


def run():
    controls()
    layer_controls()
    with redirect_stdout(None):
        runs = [device.replay(point, key) for point, key in device.ATTEMPTS.items()]
        rates = grid.two_term_rates()
        values, _, bins, menu, retry, fixed = units.price_inputs()
        terminal = grid.prices()[-1]
        paired = archived_rates()["paired"]
    phase = [max(device.phase_price(run[j], 2, rate) for run in runs)
             for j, rate in enumerate(rates)]
    refresh = max(D(10), max(row[3] for run in runs for group in run for row in group))
    for run in runs:
        for group in run:
            for half in (group[:4], group[4:]):
                assert device.comparison(half, 2)[1] > 0
    rule = transfer(menu, rates, phase)
    print("Calibrated paired phase prices and refresh, ms", *(round(t*1000, 9) for t in phase), refresh)
    print("Ratio, base gain, shift loss, coefficients", *(round(t, 10) for t in (
        rule.ratio, rule.base_gain, rule.shift_loss, *rule.coefficients())))
    census = height.inventory(values, bins, rates[0])
    cells, sizes = population(values, bins, rule)
    assert min(c-g for c, g, *_ in cells) >= rule.minimum-rule.base_gain
    del values, bins
    alternatives = layer_choices(rule, cells, sizes)
    print("First five prefix sizes", sizes[:5])
    generic = (fixed-3600-100*YEAR-41*3045904)/(82+2*grid.SLOTS)
    fees = retry, fixed, generic, terminal, grid.SPAN*(paired[1]-paired[0]), refresh
    for label, rate in (("nominal", D(1)), ("99%", D(".99"))):
        compare(label, rate, rates, rule, menu, cells, sizes, alternatives, census, fees)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    with localcontext() as context:
        context.prec = 60
        run()
