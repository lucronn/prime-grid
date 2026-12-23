"""Stress all step prices and invert the funded 40-bit fourth-power plans."""
from argparse import ArgumentParser
from bisect import bisect_left
from dataclasses import dataclass
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from math import ceil
from pathlib import Path
from struct import pack

from flint import arb, ctx

import gfn_family_four_even_order as order
import gfn_family_intervals as spans

cost, square, twist = order.cost, order.square, order.twist
RECOVERY, SPAN, YEAR = square.RECOVERY, square.SPAN, square.YEAR
RATIO = cost.PREMIUM
LOW, HIGH = 332_192_594, 333_190_935
LIMIT = order.NOMINAL*YEAR


def reductions():
    """Exact integration-fee release for each possible actual full-span count."""
    mixed, plain = spans.inherited(True), spans.inherited(False)
    draw, publish = spans.boundary(5)
    assert (draw, publish, spans.RESTORE) == tuple(map(F, ("34.324597","12.853344","160.2131")))
    tail = HIGH-317*SPAN
    width = square.PLAIN
    last_draws = ceil(F(tail, width))
    assert LOW-316*SPAN > width and last_draws == 516
    assert (mixed.exports, plain.exports) == (663, 684)
    full = spans.plain_cap(SPAN)
    short = spans.plain_cap((SPAN+width+1)//2)
    last = spans.plain_cap(tail)
    double = max(plain.loaded+last, 2*short)
    for r in range(1, width+1):
        left, right = square.lengths(SPAN+r, width)
        assert left+right == SPAN+r and max(left,right) <= (SPAN+width+1)//2
        assert sum((u-1)//width+1 for u in (left,right)) <= 684
    print("Check ns mixed, plain, cap, split half, tail, last pair",
          mixed.loaded, plain.loaded, full, short, last, double)
    result = {}
    for beta in (316,317):
        for s in range(2,27,4):
            h = beta-2*s+1
            assert 0 < h <= 316
            plain_draws = (317-h)*683 + (beta-316)*last_draws
            draws = h*662+plain_draws
            exports = draws+beta+1
            exits = h-1+663+plain_draws
            checks = h*mixed.loaded+(316-h)*plain.loaded+(full if beta==316 else double)
            saved = draw*(318*683-draws)+publish*(318*684-exports)
            saved += spans.RESTORE*(317-beta)+F(18_340_652_215_000-checks,10**6)
            saved += 2*(13_959-exits)
            result[beta,s] = saved
            # Counts are monotone between the split transitions.
            cut = 317*SPAN
            cases = (LOW,cut-1) if beta==316 else (cut,cut+1,cut+width,cut+width+1,HIGH)
            for length in cases:
                threshold = length-(2*s*SPAN-1)
                at = used = cuts = touched = 0
                parts = list(square.lengths(length, width))
                for size in parts:
                    block = square.MIXED if at < threshold else width
                    count = (size-1)//block+1
                    touched += int(at<threshold)
                    used += count
                    cuts += 1 if at+size<=threshold else count+int(at<threshold)
                    at += size
                assert at==length and used<=draws and cuts<=exits and touched==h
                assert used+len(parts)<=exports and len(parts)<=beta+1
    return result


def full_prices(classes, release):
    """Stress the complete primary step bill. Keep the old exit surcharge separate."""
    rows = []
    credits = []
    ambiguous = 0
    for (b,s,top,n),(amount,k,_) in zip(classes, square.coefficients(classes), strict=True):
        prior = 2*max(0,square.exit_cap(b,s)-13_959)
        steps = amount-prior+k*square.RATE
        price = steps*RATIO+prior
        if release:
            ambiguous += int(top//SPAN != b)
            credit = prior+min(release[beta,s] for beta in range(b,top//SPAN+1))
            assert credit>0
            credits.append(credit)
            price -= credit
        rows.append((price,(b,top,s),n))
    if release:
        print("Ambiguous histogram keys, credit range ms", ambiguous, float(min(credits)),float(max(credits)))
    return sorted(rows)


def charged(budget):
    """Integrate the class-price staircase once for the quota searches."""
    totals = [F(0)]
    before = 0
    for value, stop in zip(budget.prices, budget.floors, strict=True):
        totals.append(totals[-1]+value*(stop-before))
        before = stop

    def seconds(n):
        j = bisect_left(budget.floors,n)
        lower = budget.floors[j-1] if j else 0
        return ceil((totals[j]+(n-lower)*budget.prices[j])/1000)

    for quota in (1,1_548_383,square.CAP):
        assert 1000*seconds(quota)+order.SORT == budget.charge(quota)
    return seconds


@cache
def grants(n):
    return RECOVERY.capacities(n, RECOVERY.MASS)[0]+5000


@cache
def base_fees(n, windows, fees):
    plan = square.menu.grid.depth.Plan("twist",windows,n,grants(n),D(0),D(0),D(0))
    return square.charges(plan,fees)


@cache
def risks(n):
    cap = grants(n)
    prev = D(1)
    terms = []
    for gap in RECOVERY.MASS.gaps:
        r = RECOVERY.pressure(n-gap, RECOVERY.MASS, (cap,cap), square.grid.INFLATION)[0]
        assert 0<=r<=prev
        terms.append((prev-r,n-gap))
        prev = r
    return terms


def threshold(n, windows, loss):
    # The suffix estimate is <= the chord: with shorter-candidate rate
    # >= p, (1-gross)/(1-shortest)^gap >= (1-fill)+fill*(1-p)^(n-gap).
    # Thus the pressure-weighted score increases strictly in p.
    terms = risks(n)
    fill = 1-D(loss)/n
    unit = square.grid.PROBABILITY*square.menu.grid.BITS(4*windows)
    debit = square.grid.DEBIT+D(256)/((windows << 22)-1)

    def score(density):
        fail = 1-density*unit
        return fill*sum(w*(1-fail**jobs) for w,jobs in terms)-debit

    lo, hi = D(".94"), D("1.06")
    assert score(lo)<twist.TARGET<score(hi)
    for _ in range(56):
        mid = (lo+hi)/2
        if score(mid)>=twist.TARGET:
            hi = mid
        else:
            lo = mid
    assert score(lo)<twist.TARGET<=score(hi)
    return hi


@dataclass(frozen=True)
class Price:
    tick: int
    jobs: int
    nominal: F
    capacity: int
    density: D
    needed: F
    next_bill: F
    windows: int


def test(label, budget, fees, retry_rate, screen, *, density=D(1), invert=True):
    seconds = charged(budget)
    rows = []
    digest = sha256()
    for tick,plan,_,fixed,late in order.plans(density,budget.loss,fees):
        w = plan.windows

        def bill(n):
            other, screening = base_fees(n,w,fees)
            assert screening == late
            change = (retry_rate-square.menu.MIXED)*square.PREMIUM*grants(n)*SPAN
            return other+change+screen*late+1000*seconds(n)+order.SORT

        assert base_fees(plan.jobs,w,fees)==(fixed,late) and plan.grants==grants(plan.jobs)
        nominal = bill(plan.jobs)
        if invert:
            lo,hi = 1_400_000,square.CAP
            assert bill(lo)<=LIMIT<bill(hi)
            while hi-lo>1:
                n = (lo+hi)//2
                if bill(n)<=LIMIT:
                    lo = n
                else:
                    hi = n
            assert bill(lo)<=LIMIT<bill(hi)
            required = threshold(lo,w,budget.loss)
            digest.update(pack("<5Q",tick,plan.jobs,seconds(plan.jobs),lo,seconds(lo)))
        else:
            lo,hi,required = plan.jobs,plan.jobs+1,density
        rows.append(Price(tick,plan.jobs,nominal,lo,required,bill(lo),bill(hi),w))
    assert len(rows)==49
    best = min(rows,key=lambda row:row.nominal)
    print(label,"density, bits, jobs, grants, seconds, years, savings, percent, ratio",
          density,best.tick/16,best.jobs,grants(best.jobs),seconds(best.jobs),
          *(round(float(x),10) for x in (best.nominal/YEAR,(LIMIT-best.nominal)/YEAR,
                                        100*(LIMIT-best.nominal)/LIMIT,LIMIT/best.nominal)))
    if not invert:
        return best
    limit = min(rows,key=lambda row:row.density)
    print("Quota digest",digest.hexdigest())
    for row in rows:
        if min(abs(row.tick-best.tick),abs(row.tick-limit.tick))<=1:
            print("Tick, jobs, seconds, nominal years, capacity, funded seconds, yield",
                  row.tick,row.jobs,seconds(row.jobs),round(float(row.nominal/YEAR),10),
                  row.capacity,seconds(row.capacity),round(row.density,15))
    for offset in (D("-1e-15"),D("1e-15")):
        p = square.grid.PROBABILITY*square.menu.grid.BITS(4*limit.windows)*(limit.density+offset)
        value, cap = twist.score(limit.capacity,p,D(budget.loss),limit.windows)
        assert cap==grants(limit.capacity) and (value>=twist.TARGET)==(offset>0)
    print("Best yield, lost percent, bits, grants, funded and next years",
          round(limit.density,16),round(100*(1-limit.density),12),limit.tick/16,
          grants(limit.capacity),float(limit.needed/YEAR),float(limit.next_bill/YEAR))
    return best


def ceilings(best, rows, quota_budget):
    # Optimistic same-quota comparison. Give free access to the cheapest
    # shallow entries and remove every primary rounding and ranking charge.
    left = best.jobs
    floor = F(0)
    for price,_,count in rows:
        size = min(left,count)
        floor += size*price
        left -= size
    assert left==0
    print("Fixed count, maximum further ordering reserve in years",
          float((quota_budget.charge(best.jobs)-floor)/YEAR))
    # Cover any fixed selected list and any supported retry at the
    # most expensive step rate. No claim of equality at this bound.
    steps = HIGH*best.jobs+square.PREMIUM*SPAN*grants(best.jobs)
    safe = (LIMIT-best.nominal-1000)/(steps*square.menu.MIXED*RATIO)
    print("Guaranteed further step-price headroom percent",float(100*safe))


def campaign(paths):
    classes,samples,hazard,variance,fees = order.prepare(paths)
    release = reductions()
    assert 22*(-arb(27)).exp()<arb("1e-10")
    mixed_rate = square.menu.MIXED
    plain_stress = max(mixed_rate,square.menu.PLAIN*RATIO)
    full_rate = mixed_rate*RATIO
    for name,rows,retry in [
        ("Mixed",order.by_price(classes,RATIO,F(1)),mixed_rate),
        ("Primary both",order.by_price(classes,RATIO,RATIO),plain_stress),
        ("All",full_prices(classes,None),full_rate),
        ("Recount",full_prices(classes,release),full_rate),
    ]:
        print("Scenario",name)
        budget = order.budget(rows,samples,hazard,variance,False)
        if name=="Primary both":
            test("Published",budget,fees,mixed_rate,cost.HOST,invert=False)
        best = test(name,budget,fees,retry,cost.HOST)
        if name in ("All","Recount"):
            ceilings(best,rows,budget)
            width = test(name+" width",budget,fees,retry,cost.WIDTH)
            ceilings(width,rows,budget)
        if name=="Recount":
            test("Yield loss",budget,fees,retry,cost.HOST,density=D(".99"),invert=False)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable all checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("paths",type=Path,nargs=3,help="40-bit live z and both rank samples")
    with ctx.workprec(224), localcontext() as context:
        context.prec = 60
        campaign(parser.parse_args().paths)
