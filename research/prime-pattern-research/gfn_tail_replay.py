"""Check the paired full-width timing record and estimate fixed-plan costs offline."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import localcontext
from math import isfinite
from statistics import mean

import gfn_depth_mix as mix
import gfn_guarantee as recovery
import gfn_screen_cap as caps
import gfn_t4
import gfn_tail_repeat as repeat
from gfn_bases import RAW, YEAR, archived_rates
from gfn_prepare import L, power, schedule
from gfn_tail_t4 import Trial
from mersenne_guarded_replay import RACE


STEPS = (110_894_726, 222_298_111)


def measurements(log, odd):
    lines = iter(log.splitlines())
    assert next(lines) == f"DEVICE Tesla T4 7.5 D {odd}"
    assert next(lines) == "MATCH 27 1"
    assert next(lines) == "MATCH 28 1"
    assert next(lines) == "PASS GMP field parity"
    result = []
    for phase, label in enumerate(("MIXED", "PLAIN")):
        rows = []
        for i in range(6):
            tag, position, *fields = next(lines).split()
            assert tag == label and position == str(i) and len(fields) == 3
            values = tuple(map(float, fields))
            assert all(isfinite(t) and t > 0 for t in values)
            rows.append(values)
            step = 28+64*(phase*6+i+1)
            assert next(lines) == f"MATCH {step} {int(i in (0,5))}"
        result.append(list(zip(*rows)))
    assert next(lines) == Trial.success and next(lines, None) is None
    return result


def cost(rates, steps=STEPS):
    return sum(n*t for n, t in zip(steps, rates, strict=True))/1000


def study(trial, attempt, old, price):
    runner = gfn_t4.supervisor(trial)
    run = runner.latest(RACE/("cuda-"+trial.name), attempt)
    report = gfn_t4.inspect_run(run, runner)
    odd = trial.identity["odd"]
    assert (run/"source"/gfn_t4.SCHEDULE).read_text() == schedule(odd)
    actual = (power(odd,L).bits()-1, STEPS[1])
    data = measurements(report["trial"], odd)
    means = [tuple(mean(phase[i]) for phase in data) for i in range(3)]
    peaks = [tuple(max(phase[i]) for phase in data) for i in range(3)]
    qualifiers = {}

    def half(i, start):
        return cost([mean(phase[i][start:start+3]) for phase in data])

    for i, name in enumerate(("paired", "two", "four")):
        wins = [sum(t < b for t, b in zip(phase[i], phase[0])) for phase in data]
        halves = [1-half(i,j)/half(0,j) for j in (0,3)]
        lower_peaks = all(a < b for a, b in zip(peaks[i], peaks[0]))
        qualified = min(halves) >= .02 and min(wins) >= 5 and lower_peaks
        scaled = [t*a/b for t, a, b in zip(old, means[i], means[0])]
        print(name, "mean ms, peak ms, weighted ms", means[i], peaks[i], cost(means[i])*1000/sum(STEPS))
        print("Wins, halves %, weighted %, replicate", wins, [100*x for x in halves],
              100*(1-cost(means[i])/cost(means[0])), qualified)
        print("At input weights %", 100*(1-cost(means[i],actual)/cost(means[0],actual)))
        print("Peak years, saved %, speedup, mean ratios on reference years",
              price(peaks[i]), 100*(1-price(peaks[i])/price(peaks[0])),
              price(peaks[0])/price(peaks[i]), price(scaled))
        if qualified:
            qualifiers[name] = tuple(max(s, p, t*p/b)
                                     for s, p, t, b in zip(scaled, peaks[i], old, peaks[0]))
    return qualifiers


def verification(work):
    runner = gfn_t4.supervisor()
    run = runner.latest(RACE/"cuda-gfn-product", recovery.TRIAL)
    with redirect_stdout(None):
        report = gfn_t4.inspect_run(run, runner)
        prices = tuple(map(float, recovery.measurements(report["trial"])[2:]))
    _, _, check = recovery.costs(3276, 9, 5, prices)
    # This envelope covers all supported lengths. Its retry count is for
    # the older quota, so use only the per-job cost here.
    with redirect_stdout(None):
        envelope = recovery.thresholds(3276, 5, work, prices)
    assert check <= envelope < work/10
    print("Verification seconds, envelope, % and remaining seconds",
          check, envelope, 100*envelope/work, work/10-envelope)


def capped_prices(archive, factor, work):
    # Select the original caps and quotas before applying any timing credit.
    stress = mix.Law(supply=.80, dispersion=200, rates=.99)
    cases = [(mix.Law(),1.05,1), (stress,1.10,1), (stress,1.10,2)]
    for law, upper, multiplier in cases:
        for extra in (0, caps.EXTRA):
            grid = {}
            for b in mix.DEPTHS:
                _, _, plan, n = caps.study(archive, b, factor*multiplier, law, extra,
                                           upper, quiet=True)
                grid[b] = plan, n
            bits = min(grid, key=lambda b: grid[b][0].years)
            plan, n = grid[bits]
            caps.audit(archive, plan, bits, factor*multiplier, law, n, extra, upper)
            assert n > extra
            saved = (archive.work-work)*(n-extra)/YEAR
            updated = plan.years-1.10*saved
            print("Supply, multiplier, extra, depth, stage, cap, GFN, Mersenne, score",
                  law.supply, multiplier, extra, bits, plan.stage, plan.cap, n, plan.prefix, plan.score)
            print("Previous, adjusted, saved %, speedup, retaining absolute overhead",
                  plan.years, updated, 100*(1-updated/plan.years),
                  plan.years/updated, plan.years-saved)


def compare(first, second):
    assert sum(STEPS) == mix.HEIGHT-2
    archive = mix.Archive()
    law = mix.Law()
    fixed = mix.optimize(archive, 69, law)
    mix.audit(archive, fixed, law)
    assert (fixed.gfn, fixed.mersenne) == (1_654_351, 238_203)
    factor = 1.25*.101525795*2**9/60
    reference = fixed.years+RAW*60*(1+factor*(2**8-1))/YEAR
    assert round(reference, 2) == 141860.41
    old = tuple(1000*float(t) for t in archived_rates()["paired"])
    assert abs(cost(old)-archive.work) < 1e-6

    def price(rates):
        # Keep proof reserves, the job setup fee, Mersenne prefix and screening.
        return reference+fixed.gfn*1.10*(cost(rates)-archive.work)/YEAR

    initial = study(Trial, first, old, price)
    if not second:
        return
    confirmation = study(repeat.Trial, second, old, price)
    offers = {}
    for name in sorted(initial.keys() & confirmation.keys()):
        rates = tuple(map(max, initial[name], confirmation[name]))
        offers[name] = rates
        print("Qualified", name, "rates, main seconds, fixed years", rates, cost(rates), price(rates))
    if not offers:
        print("No replicated gain")
        return
    best = min(offers, key=lambda name: cost(offers[name]))
    rates = offers[best]
    work = cost(rates)
    verification(work)
    assert price(rates) < reference
    print("Selected", best, "main saved %, fixed saved %, speedup",
          100*(1-work/archive.work), 100*(1-price(rates)/reference), reference/price(rates))
    print("Break-even extra seconds per improved slot, overhead % at break-even",
          1.10*(archive.work-work), 100*(1.10*archive.work/work-1))
    capped_prices(archive, factor, work)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    parser = ArgumentParser()
    parser.add_argument("attempt")
    parser.add_argument("replication", nargs="?")
    args = parser.parse_args()
    with localcontext() as ctx:
        ctx.prec = 55
        compare(args.attempt, args.replication)
