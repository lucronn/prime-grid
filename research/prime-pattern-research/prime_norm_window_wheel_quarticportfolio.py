"""Reprice a fixed 9M Mersenne and six-release quartic search at common odds."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from json import loads
from math import expm1

import mersenne_transform_schedule as mersenne
import prime_norm_window_wheel_quarticturncost as pricing

steps = pricing.steps
YEAR = pricing.limb.YEAR
CREDIT = D(".2366")
EXTRA_DEBIT = D(".0020021")
REMOVE = 780_000


def inventory():
    exponents, hazard, remaining = mersenne.inventory()
    count = int(exponents.searchsorted(mersenne.NINE, side="right"))
    assert mersenne.NINE == 369_177_120 and count == 727_173
    squares = int(exponents[:count].sum())
    assert squares == int(remaining[:count].sum()) + mersenne.STEPS == 255_120_574_039_043
    chance = -expm1(-float(hazard[:count].sum()))
    assert CREDIT < D(str(chance))
    print("Mersenne slots, work, modeled chance, credit", count, squares, chance, CREDIT)

    report = mersenne.HERE.parents[1] / "broad-screen/cuda/summary.json"
    trials = loads(report.read_bytes(), parse_float=D)["trials"]
    rates = []
    segments = []
    for row in trials:
        if row["plan"] == "1:512:9:1K:101":
            assert row["max_exp"] == mersenne.NINE
            assert len(row["seconds"]) == 2
            segments.extend(seconds/2048 for seconds in row["seconds"])
            rate = sum(row["seconds"])/4096
            assert abs(rate*1000-row["checked_ms"]) < D("1e-12")
            rates.append(rate)
    assert len(rates) == 2
    return count, squares, [*rates, max(segments)]


def joint(score, credit, extra):
    # Remove the quartic execution debit from the product and pay it in full.
    debit = steps.DEBITS
    return 1-(1-credit)*(1-score-debit)-debit-extra


def prefix():
    with redirect_stdout(None):
        samples = [pricing.observations(attempt, chain, single=True)[0]
                   for chain, attempt in ((False, pricing.SINGLE_SHORT), (True, pricing.SINGLE_LONG))]
        cost = dict(pricing.prices(samples))["single"]
        original, _ = steps.emit.plans()
    scores = steps.opening.frontier.scores
    floors = scores(original, steps.SHALLOW, steps.opening.PAIRS)
    full = steps.candidate(pricing.SINGLE_DEPTHS, floors)
    assert full.count == 2_182_725 and full.work == 725_614_420_590_447
    baseline = D(steps.quote(full, cost)[0])/steps.flow.YEAR
    assert round(baseline, 2) == D("259378.68")
    rows, pairs = full.plan()
    rows = rows[:6]
    depth, end, _, quota = rows[-1]
    keep = full.count-REMOVE-sum(row[2] for row in rows[:-1])
    assert 0 < keep <= quota
    rows[-1] = depth, end, keep, quota
    work = sum(n*size for (_, _, n, _), size in zip(rows, steps.SIZES[:6], strict=True))
    assert work == 466_210_907_598_543
    omitted = D(full.work-work)*cost[0]/steps.flow.YEAR
    partial = scores(rows, steps.SHALLOW, pairs[:6])
    print("Quartic baseline, years saved, retained upper price", baseline, omitted, baseline-omitted)
    print("Sixth release, retained work", rows[-1], work)
    print("Quartic scores", *partial)
    p = 61*D("1.781072425")/332_192_809
    coarse = 1-steps.DEBITS-(1-min(full.scores)-steps.DEBITS)/(1-p)**REMOVE
    assert coarse <= min(partial)
    print("Coarse suffix check, combined stress", coarse, joint(coarse, CREDIT, EXTRA_DEBIT))
    for extra in (D(0), EXTRA_DEBIT):
        combined = [joint(q, CREDIT, extra) for q in partial]
        assert all(v >= f for v, f in zip(combined, floors, strict=True))
        required = max((f-q+extra)/(1-q-steps.DEBITS)
                       for q, f in zip(partial, floors, strict=True))
        print("Extra debit, combined scores, required credit", extra, *combined, required)
    weakened = steps.queue.cost.verify(steps.SHALLOW, rows, rate=D(".99"))[0]
    print("99% rate and credit, first score only", joint(weakened, CREDIT*D(".99"), EXTRA_DEBIT))
    print("Marginal-only union floor, no joint assumption", max(min(partial), CREDIT-EXTRA_DEBIT))
    return baseline, baseline-omitted


def price(count, squares, rates, baseline, kept):
    # Use the widest eligible exponent and the worst parity count on every proof.
    span = (mersenne.NINE+1023)//1024
    native_steps = count*(span + 10 + 96*1033)
    cpu = count*((span + 4*10 + 7680)*D(".7898870832577813") + 11*D("196.405"))
    print("CPU verification, serial years", cpu/YEAR)
    for stressed in (False, True):
        fixed = cpu + count*1024
        units = squares + native_steps
        if stressed:
            units += squares*D(".01")
            fixed += count*3600 + 100*YEAR
        ceiling = (D(".90")*baseline-kept)*YEAR
        print("Stress, 10% maximum step ms", stressed, (ceiling-fixed)*1000/units)
        for label, rate in zip(("faster mean", "slower mean", "slowest segment"), sorted(rates), strict=True):
            total = kept + (fixed+units*rate)/YEAR
            print(label, "ms, total years, saving %, speedup, margin to 10% years",
                  rate*1000, total, 100*(1-total/baseline), baseline/total, D(".90")*baseline-total)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    with localcontext() as context:
        context.prec = 60
        assert YEAR == 31_557_600
        price(*inventory(), *prefix())
