"""Reprice the portable graph change on the fixed 40-bit fourth-power inventory."""
from argparse import ArgumentParser
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from math import ceil
from pathlib import Path

from flint import ctx

import gfn_family_four_even_margin as primary
import gfn_family_four_even_margin_check as check

# Microseconds in gfn_family_four_mark_host.py, panels 4 through 7.
# Columns are incumbent, prior fourth-power graph and shared graph.
PANELS = [
    (593782, 672487, 643424),
    (571413, 657063, 623789),
    (523136, 594067, 575750),
    (657836, 737927, 712504),
]
WIDTHS = [
    (147278, 168738, 169548),
    (162431, 192739, 182572),
    (151353, 161726, 156423),
    (154906, 178822, 178658),
    (147262, 173025, 167086),
    (149697, 156924, 154282),
    (142588, 173865, 156398),
    (146304, 166786, 155374),
    (146776, 163319, 156123),
    (160116, 170180, 159307),
    (289299, 311665, 298042),
    (281051, 313182, 304328),
    (267106, 330573, 317326),
]


def ratio(rows, index):
    largest = max(F(row[index],row[0]) for row in rows)
    return F(ceil(largest*10**7),10**7)


def decimal(value):
    return D(value.numerator)/value.denominator


def replay(paths):
    counts, hits = check.audit.census(paths[0],paths[1:])
    assert [h.total() for h in hits]==[17584,17518]
    premium = D(498_989_671_330)/489_359_784_594
    ranked = check.ranked_classes(counts,premium)
    hazard = max(check.audit.exposure(h.total())[0] for h in hits)
    batches, debit = check.audit.packing(ranked, counts, hits, hazard,
                                        check.audit.variance_rate(), True)
    return check.prefix_price(batches), debit, premium


def confirm_quotas(funded, loss, premium, density, plans):
    # Reconstruct the window counts and charges independently. At lower
    # yield invert the independent risk bound on both sides of the quota.
    points = []
    for tick, plan, previous, _, _ in plans:
        w = check.audit.root((1<<(tick-46*16))-1,16)+1
        assert w==plan.windows and previous<check.audit.TARGET<=plan.score
        n = plan.jobs
        if density==1:
            jobs,grants,prior,score = check.audit.quota(w,loss)
            assert (jobs,grants)==(n,plan.grants)
            assert abs(prior-previous)<D("1e-36") and abs(score-plan.score)<D("1e-36")
        else:
            assert check.threshold(w,n,loss)[1]<=density<check.threshold(w,n-1,loss)[0]
        base = check.quote(w,D(0),premium,funded)(n)
        late = check.quote(w,D(1),premium,funded)(n)-base
        points.append((tick,w,n,base,late))
    assert len(points)==49
    ceiling, tick = max(((check.LIMIT-base)/late,k) for k,w,n,base,late in points)
    floor, free_tick = min((base/check.audit.YEAR_MS,k) for k,w,n,base,late in points)
    print("Yield, maximum screen ratio, bits, free screen years and bits",
          density,round(ceiling,10),tick/16,round(floor,10),free_tick/16)
    return points


def run(paths):
    for i in range(3):
        assert sum(row[i] for row in PANELS)==sum(row[i] for row in WIDTHS)
    classes, samples, hazard, variance, fees = primary.order.prepare(paths)
    rows = primary.full_prices(classes, primary.reductions())
    budget = primary.order.budget(rows,samples,hazard,variance,False)
    retry = primary.square.menu.MIXED*primary.RATIO
    funded, loss, premium = replay(paths)
    assert loss==budget.loss
    for density in (D(1),D(".99")):
        plans = primary.order.plans(density,loss,fees)
        points = confirm_quotas(funded,loss,premium,density,plans)
        for label, series in (("Panel",PANELS),("Width",WIDTHS)):
            costs = []
            for column in (1,2):
                factor = ratio(series,column)
                rate = decimal(factor)
                invert = density==1 and column==2
                best = primary.test(f"{label} arm {column} at {rate}",budget,fees,retry,factor,
                                    density=density, invert=invert)
                years,k,w,n = min(((base+rate*late)/check.audit.YEAR_MS,tick,w,n)
                                   for tick,w,n,base,late in points)
                assert (k,w,n)==(best.tick,best.windows,best.jobs)
                assert abs(years-decimal(best.nominal/primary.YEAR))<D("1e-12")
                if invert:
                    price = check.quote(w,rate,premium,funded)
                    assert check.affordable(price)==best.capacity
                    lo, hi = check.threshold(w,best.capacity,loss)
                    assert lo-D("1e-17")<=best.density<=hi+D("1e-17")
                    print("Checked nominal quota, windows, prior and achieved, yield bracket",
                          best.jobs,w,*(round(value,18) for value in check.audit.quota(w,loss)[2:]),
                          round(lo,20),round(hi,20))
                    primary.ceilings(best,rows,budget)
                costs.append(years)
            print(label, "yield, graph saving years, percent, speedup", density,
                  *(round(v,10) for v in (costs[0]-costs[1],100*(1-costs[1]/costs[0]),costs[0]/costs[1])))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable pricing checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("paths",nargs=3,type=Path,help="40-bit live z and the two compatible rank files")
    with ctx.workprec(224), localcontext() as context:
        context.prec = 65
        run(parser.parse_args().paths)
