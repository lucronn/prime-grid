"""Replay matched T4 receipts and transfer the pilot prices to the reduced list."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from functools import cache

import gfn_dither_columns_receipt as receipt
import gfn_private_prefix as policy


PROTECTED = {"high": "319498f0e02b4a078d21b224b3e44ec4",
             "low": "f0152f1858fb42c7935e690e4675e37c"}
NAMES = ("reference", "deferred", "columns", "shuffle")


def savings(before, after):
    return 100*(1-after/before)


def raw(rows, arm):
    return sum(times[arm]*length for times, _, _, length in rows)


def compare(run, arm, prices):
    phases, draw, _ = run
    old = new = D(0)
    ratios = []
    calibrated = []
    for rows, price in zip(phases, prices, strict=True):
        before = raw(rows,0)+draw+rows[-1][1][0]
        after = raw(rows,arm)+draw+rows[-1][1][arm]
        old += before
        new += after
        ratios.append(after/before)
        peak = max(row[0][arm] for row in rows)
        baseline = max(row[0][0] for row in rows)
        calibrated.append(max(peak/1000, price*peak/baseline, price*raw(rows,arm)/raw(rows,0)))
    rows = phases[0]+phases[1]
    halves = [phases[0][i:i+2]+phases[1][i:i+2] for i in (0,2)]
    late = [row for row in rows if row[2][0] not in ("0",str(arm))]
    assert len(late)==4 and all(len(half)==4 for half in halves)
    checks = [savings(raw(group,0),raw(group,arm)) for group in (*halves, late)]
    wins = sum(row[0][arm]<row[0][0] for row in rows)
    gain = savings(old,new)
    print(NAMES[arm], "charged ms", round(old,5),round(new,5),"wins",wins,
          "mixed, plain, combined, halves and later-only savings %",
          *(round(x,6) for x in [*(100*(1-r) for r in ratios),gain,*checks]))
    print("Calibrated ms",*(round(x*1000,9) for x in calibrated))
    passed = gain>=1 and max(ratios)<1 and min(checks)>0
    return passed, max(ratios), calibrated


@cache
def prior():
    with redirect_stdout(None):
        runs = {p:policy.trial.replay(p,key) for p,key in PROTECTED.items()}
        assert policy.trial.evaluate(runs)
        rates = policy.grid.two_term_rates()
        prices, draw, export = policy.prices.calibrated(runs,rates)
    assert draw==D("19.006243") and export==D("4.154600")
    return rates,prices,draw,export


@cache
def population():
    rates, _, _, _ = prior()
    with redirect_stdout(None):
        values, bins, menu, retry, fixed, credit = policy.census()
        profile = policy.test_signs(values,bins,rates)
    assert len(values)==4_670_380
    return values,bins,menu,retry,fixed,credit,profile


def invoice(phase, draw, export):
    values,bins,menu,retry,fixed,credit,profile = population()
    rates, _, _, _ = prior()
    rule = policy.budget.transfer(menu,rates,phase)
    layers = None
    if rule.shift_loss+rule.ratio*rule.premium>0:
        cells,sizes = policy.budget.population(values,bins,rule,subset=True)
        layers = cells,sizes,policy.budget.layer_choices(rule,cells,sizes)
    result = []
    for label,rate,_ in policy.BASELINES:
        with redirect_stdout(None):
            jobs,_,total,_ = policy.projected(label,rate,menu,len(values),profile,rule,
                                              (retry,fixed,credit,draw,export),
                                              diagnostic=False,layers=layers)
        result.append((jobs,total))
    return result


@cache
def reference():
    _, prices, draw, export = prior()
    base = invoice(prices,draw,export)
    assert [(n,round(x,2)) for n,x in base]==[
        (1_653_919,D("101111.09")),(1_670_651,D("102111.17"))]
    return base


def sensitivity(jobs, old, new):
    retries, _ = policy.recovery.capacities(jobs,policy.recovery.PAIRED)
    intervals = 318*jobs+D("1.05")*retries
    years_per_us = intervals*(1<<20)/(1_000_000*policy.YEAR)
    print("T4-years per extra microsecond, break-even microseconds, years at +25 us",
          *(round(x,6) for x in (years_per_us,(old-new)/years_per_us,new+25*years_per_us)))


def price_gate(phases, runs):
    _, rates, past_draw, past_export = prior()
    if any(p>=r for p,r in zip(phases,rates,strict=True)):
        print("No conservative gain in at least one phase")
        return False
    draw = max(past_draw,*(r[1] for r in runs))
    export = max(past_export,*(r[2] for r in runs))
    print("Joint step prices, refresh and conversion ms",
          *(round(p*1000,9) for p in phases),draw,export)
    base = reference()
    current = invoice(phases,draw,export)
    passed = True
    for (label,_,_),(_,old),(jobs,new) in zip(policy.BASELINES,base,current,strict=True):
        print(label,jobs,"T4-years before, after, saved, %, speedup",
              *(round(x,8) for x in (old,new,old-new,savings(old,new),old/new)))
        sensitivity(jobs,old,new)
        passed &= new<old
    return passed


def evaluate(high, low=None):
    _, prices, _, _ = prior()
    print("Earlier paired prices in ms",*(round(x*1000,9) for x in prices))
    passing = []
    for arm in (1,2,3):
        passed, worst, phase = compare(high,arm,prices)
        if passed and price_gate(phase,[high]):
            passing.append((worst,arm,phase))
    if not passing:
        print("Pilot stopped. Keep prior rates.")
        return None
    _,chosen,high_phase = min(passing)
    print("Selected at high D",NAMES[chosen])
    if low is None:
        return chosen
    for arm in (1,2,3):
        passed,_,phase = compare(low,arm,prices)
        if arm==chosen:
            confirmed = passed
            joint = [max(h,l) for h,l in zip(high_phase,phase,strict=True)]
    if confirmed and price_gate(joint,[high,low]):
        print("Replicated",NAMES[chosen])
        return chosen
    print("Replication failed. Keep prior rates.")
    return None


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable validation assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("high")
    parser.add_argument("--low")
    args = parser.parse_args()
    with localcontext() as context:
        context.prec = 60
        high = receipt.replay("high",args.high)
        low = receipt.replay("low",args.low) if args.low else None
        evaluate(high,low)
