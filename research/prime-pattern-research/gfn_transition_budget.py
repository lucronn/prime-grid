"""Transfer verified long-transition timings to the price-ordered GFN quotas."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from itertools import product

import gfn_cost_order as aggregate
import gfn_dither_budget as budget
import gfn_dither_export_replay as trial
import gfn_dither_results as device
import gfn_doubled_order as grid
import gfn_height_gain as height
import gfn_prefix_recovery as recovery
import gfn_prime_dependence as models
import gfn_survival_product as units
import gfn_valuation_order as order
from gfn_bases import FLOOR, YEAR, archived_rates


def calibrated(runs, rates):
    with redirect_stdout(None):
        earlier = {key: device.replay(key, attempt) for key, attempt in device.ATTEMPTS.items()}
    phases = []
    for i, rate in enumerate(rates):
        options = [(device.phase_price(run[i], 2, rate), "short "+point)
                   for point, run in earlier.items()]
        for point, (data, _, _) in runs.items():
            six, paired, _, _ = zip(*data[i], strict=True)
            options.extend([(max(paired)/1000, point+" maximum"),
                            (rate*sum(paired)/sum(six), point+" mean ratio"),
                            (rate*max(paired)/max(six), point+" peak ratio")])
        value, source = max(options)
        print(("Mixed", "Plain")[i], "binding, ms", source, round(1000*value, 10))
        phases.append(value)
    refresh = max(row[3] for run in earlier.values() for group in run for row in group)
    draw = max(D(10), refresh, *(run[1] for run in runs.values()))
    export = max(run[2] for run in runs.values())
    print("Draw and export in ms", draw, export)
    return phases, draw, export


def layered(rule, minimum, n, cap, allowance, short):
    constant = max(0, rule.ratio*(rule.minimum+rule.unit)-rule.base_gain)
    weight = max(0, rule.shift_loss+rule.ratio*rule.premium)
    upper = (1-rule.ratio)*cap+constant*n
    if not weight:
        return upper, D(0)
    return upper+weight*allowance+minimum, weight*short/minimum


def controls():
    cases = trims = 0
    for slope, intercept, shift in ((".3", 210, 33), (".3", 280, -3), (".3", 310, -8)):
        rule = budget.Transfer(D(1000), D(2), D(20), D(slope), D(intercept), D(shift))
        cells = [rule.cell(b, a, 1) for b, a in (
            (1, 0), (7, 0), (11, 1), (22, 2), (30, 3), (41, 4), (52, 5), (61, 6))]
        minimum = min(c-g for c, g, *_ in cells)
        for mask in product((False, True), repeat=len(cells)):
            live = [row for row, take in zip(cells, mask, strict=True) if take]
            for n in range(1, 9):
                selected = live[:n]
                old = sum((c for c, *_ in selected), D(0))
                new = sum((c-g for c, g, *_ in selected), D(0))
                upper, lost = layered(rule, minimum, n, old, 0, sum(row[2] for row in selected))
                cut = 0
                while new > upper:
                    cut += 1
                    new -= selected[-cut][0]-selected[-cut][1]
                assert cut <= lost
                trims += cut > 0
                cases += 1
    assert trims
    print("Signed-coefficient cases and positive trims", cases, trims)


def invoice(n, cap, retry, fixed):
    retries, slow = recovery.capacities(n, recovery.PAIRED)
    with redirect_stdout(None):
        terminal = grid.prices()[-1]
        mixed, plain = archived_rates()["paired"]
    generic = (fixed-3600-100*YEAR-41*3045904)/(82+2*grid.SLOTS)
    fixed += 2*(recovery.PAIRED.pairs-grid.SLOTS)*generic
    refunds = 3*terminal*(retries-recovery.TERMINAL)+grid.SPAN*(plain-mixed)*(retries-slow)
    seconds = cap+order.ORDER_FEE+fixed+retry*retries-D("1.05")*refunds
    return seconds/YEAR+aggregate.SCREEN


def score(n, rate, fill, gross, lost, scale=D(1)):
    p = models.prime_rate(rate)
    caps = recovery.capacities(n, recovery.PAIRED)
    delivered, _ = recovery.delivery(n, p, fill, gross, recovery.PAIRED, caps, scale)
    return (delivered-recovery.RESIDUAL-models.TAIL-budget.LIFT
            -p*height.HEIGHT/height.MINIMUM*lost)


def margin(n, rate, fill, gross, lost, debit=D(0)):
    low, high = 0, 1000

    def at(ppm):
        return score(n, rate, fill, gross, lost, 1+D(ppm)/1_000_000)-debit

    assert at(low) >= FLOOR > at(high)
    while high-low > 1:
        mid = (low+high)//2
        if at(mid) >= FLOOR:
            low = mid
        else:
            high = mid
    print("Last passing and first failing ppm, scores", low, high, round(at(low), 15),
          round(at(high), 15))


def compare(label, rate, menu, census, rule, cells, sizes, choices, fees, rates, gain):
    retry, fixed, draw, export = fees
    n, retries, expected, reference = device.PLANS[label]
    law = models.sign_law(rate)
    p = models.prime_rate(rate)
    terms = height.height_terms(p, rates[0])
    mean = models.ALPHA*grid.LIVE
    minimum = min(c-g for c, g, *_ in cells)

    def quote(jobs):
        cap, extra, _ = menu.charge(jobs, law)
        fill = 1-(extra+order.hinge(jobs, mean, models.VARIANCE))/jobs
        data, _, best = height.profile(menu, jobs, cap, census, 222 if rate == 1 else 223)
        gross = ((1-(1-p)**jobs)*fill
                 +height.bonus(jobs, p, data, terms, best[0], rule.premium, rates[0]))
        allowance, short, cuts = budget.layer_targets(sizes, choices, jobs)
        limit, lost = layered(rule, minimum, jobs, cap, allowance, short)
        return score(jobs, rate, fill, gross, lost), cap, limit, fill, gross, lost, cuts

    previous = quote(n-1)[0]
    current, cap, limit, fill, gross, lost, cuts = quote(n)
    assert int(cap) == expected and recovery.capacities(n, recovery.PAIRED)[0] == retries
    assert previous < FLOOR and score(n, rate, fill, gross, 0) >= FLOOR
    print(label, n, "cuts, omissions, adjacent scores", cuts, round(lost, 11),
          round(previous, 14), round(current, 14))
    full = invoice(n, cap, retry, fixed)
    assert round(full, 2) == reference
    fractional, count, pivot = budget.fractional(cells, cap)
    uniform = cap*(1-device.MIN_STEPS*gain/device.MAX_JOB)
    intervals = 318*n+D("1.05")*retries
    per_ms = intervals*684/(1000*YEAR)
    overhead = intervals*(683*draw+684*export)/(1000*YEAR)
    print("Reference, boundary years, years per ms, minimum job", *(round(x, 9)
          for x in (full, overhead, per_ms, minimum)))
    print("Fractional count and pivot", round(count, 6), pivot)
    offers = [(uniform, "uniform"), (fractional, "fractional")]
    if current >= FLOOR:
        offers.append((limit, "layered"))
    for cost, method in offers:
        saved = (cap-cost)/YEAR-overhead
        years = full-saved
        print(method, "cap, total, saved, %, speedup, +100ms, spare ms",
              *(round(v, 9) for v in (cost, years, saved, 100*saved/full,
                                       full/years, years+100*per_ms, saved/per_ms)))
    lowest, name = min(offers)
    margin(n, rate, fill, gross, lost if name == "layered" else 0)
    print("Best, years vs uniform", name, round((uniform-lowest)/YEAR, 8))
    return uniform-lowest > 500*YEAR


def run(high, low):
    runs = {point: trial.replay(point, attempt) for point, attempt in (("high", high), ("low", low))}
    if not trial.evaluate(runs):
        print("Joint timing gate failed, retain six-field control")
        return
    controls()
    with redirect_stdout(None):
        rates = grid.two_term_rates()
        values, _, bins, menu, retry, fixed = units.price_inputs()
    prices, draw, export = calibrated(runs, rates)
    gain = min(before-after for before, after in zip(rates, prices, strict=True))
    rule = budget.transfer(menu, rates, prices)
    census = height.inventory(values, bins, rates[0])
    cells, sizes = budget.population(values, bins, rule)
    del values, bins
    choices = budget.layer_choices(rule, cells, sizes)
    fees = retry, fixed, draw, export
    results = [compare(label, rate, menu, census, rule, cells, sizes, choices, fees, rates, gain)
               for label, rate in (("nominal", D(1)), ("99%", D(".99")))]
    print("500-year refinement gate", all(results))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable receipt assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("high")
    parser.add_argument("low")
    args = parser.parse_args()
    with localcontext() as context:
        context.prec = 60
        run(args.high, args.low)
