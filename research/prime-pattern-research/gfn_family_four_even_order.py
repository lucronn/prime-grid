"""Price a fixed cheapest-survivor budget at matched conditional delivery."""
from argparse import ArgumentParser
from collections import Counter
from dataclasses import dataclass
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from math import ceil
from pathlib import Path
from struct import pack

import numpy as np
from flint import arb, ctx

import gfn_family_four_even_cost as cost
from gfn_family_four_even_census import REFERENCE, START, even, family
from gfn_family_square_stock import count_bound

square, twist = cost.square, cost.twist
SORT = 86_400_000   # One extra T4-day, milliseconds
RANKS = ("60cf9f5b75b351ed5d20fc514036f5773511c5af5d304b2865e2a7ce3913dad3",
         "c7621734eaec5d91800a5d62b3ad62c0bec225227ea2662c124b452ef16e3027")
NOMINAL = F(square.CONTROLS[D(1)])


def ball(r):
    return arb(r.numerator)/r.denominator


def load(path, dtype, digest):
    values = np.fromfile(path, dtype=dtype)
    assert path.stat().st_size == values.nbytes and sha256(values).hexdigest() == digest
    return values


def assign(classes, live, ranks):
    """Locate each sampled z in its sorted dyadic class before reordering."""
    counts = Counter()
    draws = live[ranks]
    valuations = sorted({s for _,s,_,_ in classes})
    for s in valuations:
        mask = (1 << ((s-2)//4+1))-1
        unit = (mask+1)//2
        part = live[(live & mask)==unit]
        chosen = draws[(draws & mask)==unit]
        positions = np.sort(part.searchsorted(chosen))
        # Both b and T increase weakly with z within one valuation.
        offset = seen = 0
        for b,degree,top,n in sorted(classes):
            if degree!=s:
                continue
            offset += n
            end = int(positions.searchsorted(offset))
            counts[b,top,s] += end-seen
            seen = end
        assert offset==len(part) and seen==len(positions)
    assert counts.total()==len(ranks)
    return counts


def by_price(classes, mixed, plain):
    groups = cost.priced_groups(classes,plain)
    return sorted((base+steps*square.RATE*mixed, (b,top,s), n)
                  for (base,steps,n),(b,s,top,_) in zip(groups,classes,strict=True))


@dataclass
class Budget:
    # Each prefix is charged at its maximum price. Avoid using the forecast
    # as a job guarantee by explicitly charging the expected packing loss.
    prices: list
    floors: list
    loss: int

    def charge(self, jobs):
        paid = 0
        amount = F(0)
        for price, bound in zip(self.prices,self.floors,strict=True):
            target = min(jobs,bound)
            amount += (target-paid)*price
            paid = target
            if paid == jobs:
                break
        assert paid==jobs
        return 1000*ceil(amount/1000)+SORT


def budget(rows, samples, hazard, variance, global_only):
    population = sum(n for _,_,n in rows)
    totals = [draws.total() for draws in samples]
    errors = [(arb(27)/(2*h)).sqrt() for h in totals]
    prefix = [0]*len(samples)
    prices, floors = [], []
    digest = sha256()
    localized = 0
    prior = 0
    count = 0
    packing = arb(0)
    for price,key,size in rows:
        if prices:
            step = price-prices[-1]
            assert step>=0
            packing += ball(step/(2*prices[0]))*ball(variance*count).sqrt()
        count += size
        weight = arb(0)
        for i,sample in enumerate(samples):
            prefix[i] += sample[key]
            cdf = arb(prefix[i])/totals[i]+errors[i]
            weight = max(weight,cdf)
        if global_only or weight>=1:
            weight = arb(1)
        else:
            assert weight<1
            localized += 1
        lower = count*(-ball(hazard)*population*weight/count).exp()
        # At very short prefixes exponentiation could put the exact value
        # between zero and one. Rounding the bound down is conservative.
        floor = int(lower.floor().unique_fmpz())
        best = max(prior,floor)
        assert prior<=best<=count
        digest.update(pack("<7I",*key,size,*prefix,best))
        prices.append(price)
        floors.append(best)
        prior = best
    assert prefix==totals and floors[-1]==1_844_326
    supply = variance*population/(4*(floors[-1]-square.CAP))
    assert ceil(supply)<=10
    loss = int((ball(supply)+1+packing).ceil().unique_fmpz())
    print("Global only, CDF-active prefixes, supply, packing, total debit, prefix SHA",
          global_only,localized,float(supply),float(packing),loss,digest.hexdigest())
    return Budget(prices,floors,loss)


@cache
def plans(density, loss, fees):
    result = []
    for tick in range(82*16,85*16+1):
        power = 1 << (tick-46*16)
        windows = ceil(D(power)**(D(1)/16))
        assert (windows-1)**16 < power <= windows**16
        crossing = twist.crossing(windows,density,D(loss))
        if crossing is None:
            continue
        plan, previous = crossing
        fixed, late = square.charges(plan,fees)
        result.append((tick,plan,previous,fixed,late))
    assert result
    return result


def compare(label, fees, loss, price, *, density=D(1), screen=cost.HOST):
    eligible = plans(density,loss,fees)
    charges = [price(plan.jobs) for tick,plan,previous,fixed,late in eligible]
    bills = [(primary+fixed+late*screen)/square.YEAR
             for primary,(_,_,_,fixed,late) in zip(charges,eligible,strict=True)]
    pos = min(range(len(bills)),key=bills.__getitem__)
    total = bills[pos]
    tick,plan,previous,fixed,late = eligible[pos]
    print(label, "yield, screen, depths, bits, windows, jobs, grants, years",
          density,float(screen),len(eligible),tick/16,plan.windows,plan.jobs,plan.grants,
          round(float(total),9))
    print("Scores",round(previous,18),round(plan.score,18))
    print("Primary, other, late years", *(round(float(v/square.YEAR),9)
          for v in (charges[pos],fixed,screen*late)))
    print("Saving against unchanged reference, percent, speedup",
          *(round(float(v),9) for v in (NOMINAL-total,100*(1-total/NOMINAL),NOMINAL/total)))
    print("Neighbor years",[(eligible[i][0]/16,round(float(bills[i]),8))
          for i in (pos-1,pos+1) if 0<=i<len(bills)])
    return total


def prepare(paths):
    live = load(paths[0],"<u8",REFERENCE[40][2])
    assert len(live)==4_093_353 and (live[1:]>live[:-1]).all()
    classes,lo,hi,fixtures = even.census(live,depth=40)
    samples = [assign(classes,live,load(path,"<u4",checksum))
               for path,checksum in zip(paths[1:],RANKS,strict=True)]
    del live
    assert 332_192_594<=lo<hi<=333_190_935
    rate = family.variance(max_twos=2*even.CAP,start=START)
    upper = max(count_bound(sample.total()) for sample in samples)
    assert upper==18577 and 16*(-arb(27)).exp()<arb("1e-10")
    hazard = F(upper*family.band_count(START)*START,family.DRAWS*(START-1))
    print("Max exposure",float(hazard))
    terminal = twist.proof_checks(fixtures,even=True)
    phases = cost.check_spans(classes,332_192_594,333_190_935)
    fees = tuple(square.overheads(phases,terminal))
    return classes,samples,hazard,rate,fees


def campaign(paths):
    classes,samples,hazard,rate,base_fees = prepare(paths)
    for label,mixed,plain in [("Nominal",F(1),F(1)),("Mixed",cost.PREMIUM,F(1)),
                              ("Both",cost.PREMIUM,cost.PREMIUM)]:
        print("Scenario",label)
        fees = cost.retry_fees(base_fees,plain)
        groups = cost.priced_groups(classes,plain)
        rows = by_price(classes,mixed,plain)

        def worst(jobs):
            amount,steps = square.most_expensive(groups,jobs,square.RATE*mixed)
            return amount+steps*square.RATE*mixed

        baseline = compare("Worst list",fees,6,worst)
        global_only = budget(rows,samples,hazard,rate,True)
        compare("Total exposure",fees,global_only.loss,global_only.charge)
        ordered = budget(rows,samples,hazard,rate,False)
        total = compare("CDF",fees,ordered.loss,ordered.charge)
        print("Saving against same inventory worst list",float(baseline-total))
        compare("CDF width",fees,ordered.loss,ordered.charge,screen=cost.WIDTH)
        compare("CDF 1% loss here",fees,ordered.loss,ordered.charge,density=D(".99"))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable all checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("paths",type=Path,nargs=3,help="40-bit live z, then first and second rank lists")
    with ctx.workprec(224), localcontext() as context:
        context.prec = 60
        campaign(parser.parse_args().paths)
