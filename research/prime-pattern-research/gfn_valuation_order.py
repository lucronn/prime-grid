"""Budget the cheapest surviving prefix of the doubled GFN order certificate list."""

from contextlib import redirect_stdout
from dataclasses import dataclass
from decimal import Decimal as D, ROUND_CEILING, localcontext
from hashlib import sha256
from itertools import product
from math import log, sqrt
from random import Random

import gmpy2 as mp
import numpy as np

import gfn_clipped_pool as pool
import gfn_doubled_order as grid
import gfn_doubled_screen as screen
from gfn_bases import DEBIT, FLOOR, YEAR
from gfn_joint_quota import Terms


STEP = 16
ORDER_FEE = 3600
EXTRA = grid.DEBIT+pool.LOOKUP_RISK+screen.SAMPLING_RISK
# Published arithmetic counts from the 16 blocks per band in gfn_doubled_screen.md.
SAMPLES = ((16461, 406223531), (16424, 401623613), (16284, 393349289),
           (16418, 390043048), (16251, 386158033), (16384, 383239908),
           (16322, 372785397))


def screen_prices(previous):
    """Use the frozen sample. Recompute the ceilings and density transfer."""
    with redirect_stdout(None):
        confirm, density = screen.bounds()
        _, full = screen.schedule()
    high = screen.STOP-screen.FIRST
    unit = 4*D(str(screen.BAND))*screen.AXES/(1 << 38)

    def price(calls):
        work = high*(D(".25")+D(".8")*calls/screen.bounded.BASE)
        return unit*(D("1.05")*(screen.FIRST-256)+work)/YEAR

    def upper(fraction):
        return 126+fraction*(full+110*screen.BATCHES-18)+D(max(confirm.values()))/1000

    sample = sum(D(1 << (b-25))*(D(calls)/kept+D(confirm[b])/1000)
                 for b, (kept,calls) in zip(screen.BANDS,SAMPLES,strict=True))/high
    limit = D(3686)/screen.SAMPLES+(-screen.SAMPLING_RISK.ln()/(2*screen.SAMPLES)).sqrt()
    result = {"half": previous/YEAR, "blocks": price(sample), "upper": price(upper(limit)),
              "density": price(upper(limit)*density), "all": price(upper(1)*density)}
    assert [round(x,2) for x in result.values()] == list(map(D, (
        "2701.19", "2634.20", "2718.11", "2727.50", "4550.53")))
    print("Screen years", {k: round(v,8) for k,v in result.items()})
    return result


def inventory():
    # Rebuild only the live inventory. The original study checked each strike.
    x = np.asarray(grid.LEFT, dtype="<u4")
    y = np.asarray(grid.RIGHT, dtype="<u4")
    assert int(x.max())*int(y.max()) < 1 << 32
    all_values = np.multiply.outer(x,y).ravel()
    inside = (all_values >= grid.LOW) & (all_values <= grid.HIGH)
    clipped = all_values[inside]
    del all_values, inside
    clipped.sort()
    distinct = clipped[np.r_[True, clipped[1:] != clipped[:-1]]]
    del clipped
    values = grid.remove_powers(distinct)
    del distinct
    primes = grid.progression_primes(2*grid.L, 1 << 40)
    assert len(primes) == 4882 and primes[23] < 1 << 32 < primes[24]
    live = np.ones(len(values),dtype=bool)
    for q in primes[:24]:
        hits = grid.rectangle.join(grid.LEFT,grid.RIGHT,q,grid.SHIFT,length=grid.L)
        i,j = np.divmod(hits,len(y))
        bases = x[i]*y[j]
        indexes = np.minimum(values.searchsorted(bases),len(values)-1)
        live[indexes[values[indexes] == bases]] = False
    result = values[live]
    assert len(result) == grid.LIVE
    assert sha256(result.tobytes()).hexdigest() == (
        "e10a00a40afa85f6588005a68b982fe26438c0f6b622cd55f8fcce1ea6fda973")
    return result, primes[24:]


def length(base):
    """Floor of L log2(base), checked with two outward-rounded endpoints."""
    def endpoint(mode):
        with mp.context(precision=128,round=mode):
            return int(mp.floor(grid.L*mp.log2(int(base))))
    bits = endpoint(mp.RoundDown)
    assert bits == endpoint(mp.RoundUp)
    return bits


def price_bins(values, valuations, mixed, premium):
    """Propose bins cheaply, then prove every bin by monotonicity at fixed valuation."""
    low = length(grid.LOW)
    assert length(grid.HIGH) == grid.MIXED
    bins = np.empty(len(values),dtype="<u2")
    occupied = 0
    for a in range(int(valuations.max())+1):
        indices = np.flatnonzero(valuations == a)
        if not len(indices):
            continue
        bases = values[indices]
        rough = np.floor(np.log2(bases.astype(np.float64))*grid.L)-low
        buckets = np.ceil((rough*float(mixed)+a*float(premium))/STEP)
        assert 0 <= buckets[0] <= buckets[-1] < 65536
        assert np.all(buckets[1:] >= buckets[:-1])
        starts = np.flatnonzero(buckets[1:] != buckets[:-1])+1
        occupied += len(starts)+1
        for j in np.r_[0, starts-1, starts, len(bases)-1]:
            exact = (length(bases[j])-low)*mixed+a*premium
            assert int(buckets[j]) == (exact/STEP).to_integral_value(rounding=ROUND_CEILING)
        bins[indices] = buckets
    digest = sha256(bins.tobytes()).hexdigest()
    if premium:
        assert digest == "0ef49751b589228b92b2b14f7e0dc89e3cbf5da6251fcee6d2f99dc25da283cf"
    print("Minimum mixed, occupied valuation/bucket pairs, maximum, bucket SHA256",
          low, occupied, bins.max(), digest)
    return bins, (grid.MIXED-low)*mixed


def small():
    # Compare actual greedy packing with every subset of each survivor set.
    prices = (3,3,4,4,5,5)
    cases = reversed_failures = rounding_failures = 0
    for flags in product((0,1),repeat=len(prices)):
        live = [p for p,f in zip(prices,flags) if f]
        available = [min(sum(p for p,f in zip(live,pick) if f)
                         for pick in product((0,1),repeat=len(live)) if sum(pick) == k)
                     for k in range(len(live)+1)]
        s1, s2 = live.count(3), len(live)-live.count(5)
        for n in range(1,len(prices)+1):
            for t1,t2 in product(range(n+1),repeat=2):
                total = 5*n-t1-t2
                fit = max(k for k,cost in enumerate(available) if k <= n and cost <= total)
                assert sum(live[:fit]) <= total
                if fit < min(n,len(live)):
                    assert sum(live[:fit+1]) > total
                excess = max(t1-s1,0)+max(t2-s2,0)
                missing = min(n,len(live))-fit
                assert 3*missing <= excess+2
                rounding_failures += 3*missing > excess
                reversed_failures += sum(live[len(live)-fit:]) > total
                cases += 1
    assert reversed_failures and rounding_failures
    print("Exhaustive allocations, reversed losses, unrounded failures",
          cases, reversed_failures, rounding_failures)

    # A deterministic aggregate count and identical marginal survival can
    # conceal a two-point prefix count with variance far beyond the model.
    actual_loss = sum(max(200_000-count,0) for count in (0,400_000))/2
    assert hinge(200_000,D(200_000),100) < 2300 < actual_loss == 100_000
    # Survivor sets AB, AC, BC equally likely, success probabilities in tenths.
    pairs = [((0,1),(1,2)), ((0,2),(1,1)), ((1,2),(0,1))]
    for candidate in range(3):
        rates = [rates[pair.index(candidate)] for pair,rates in pairs if candidate in pair]
        assert sum(rates) == len(rates)
    assert sum(rates[0] for _,rates in pairs) == 2 < len(pairs)


def hinge(t,mean,spread):
    if not t:
        return D(0)
    gap = mean-t
    return min(D(t), ((gap*gap+spread*mean).sqrt()-gap)/2)


@dataclass(frozen=True)
class Menu:
    minimum: D
    increment: D
    prefixes: tuple

    def worst(self,n):
        units = sum(steps*min(n,grid.LIVE-c) for c,steps in self.prefixes)
        return n*self.minimum+self.increment*units

    def charge(self,n,law):
        # Collapse all equal prefix sizes, including empty price levels.
        budget = 0
        short = D(0)
        for c,steps in self.prefixes:
            mean = D(str(law.supply))*32*c/79
            target = min(n,int(mean))
            budget += steps*(n-target)
            short += steps*hinge(target,mean,law.spread)
        lost = 1+self.increment*short/self.minimum
        return n*self.minimum+self.increment*budget, lost, budget


def menu(minimum,increment,indices):
    counts = np.bincount(indices).cumsum()[:-1]
    values,repeats = np.unique(counts,return_counts=True)
    return Menu(minimum,increment,tuple(zip(values.tolist(),repeats.tolist(),strict=True)))


def score(n,law,extra_loss):
    mean = D(str(law.supply))*32*grid.LIVE/79
    probability = D("1.781072417990198")*D(str(law.rate))*79/grid.rectangle.HEIGHT
    loss = hinge(n,mean,law.spread)+extra_loss
    return (1-(1-probability)**n)*(1-loss/n)-law.debits*DEBIT-EXTRA


def capped(prices,law,baseline):
    # Locate adjacent insufficient and sufficient quotas. Check the pair directly.
    low, high = baseline-1, baseline+1024
    while high-low > 1:
        n = (low+high)//2
        if score(n,law,prices.charge(n,law)[1]) >= FLOOR:
            high = n
        else:
            low = n
    cost, lost, budget = prices.charge(high,law)
    before = score(low,law,prices.charge(low,law)[1])
    after = score(high,law,lost)
    assert before < FLOOR <= after
    print("Jobs, score before/at, price units, extra shortage",
          high,round(before,13),round(after,13),budget,round(lost,8))
    return high,cost


def rate_margin(prices, law, jobs, budget, total):
    """Largest relative loss in the conditional prime rate at a fixed bill."""
    def bill(count):
        amount, _, _ = prices.charge(count, law)
        return total(count, amount, verbose=False)[0]

    low, high = jobs, jobs+10_000
    assert bill(low) <= budget < bill(high)
    while high-low > 1:
        middle = (low+high)//2
        if bill(middle) <= budget:
            low = middle
        else:
            high = middle
    _, extra, _ = prices.charge(low, law)
    mean = D(str(law.supply))*32*grid.LIVE/79
    filled = 1-(hinge(low, mean, law.spread)+extra)/low
    needed = (FLOOR+law.debits*DEBIT+EXTRA)/filled
    minimum = 1-((1-needed).ln()/low).exp()
    assumed = D("1.781072417990198")*D(str(law.rate))*79/grid.rectangle.HEIGHT
    assert 0 < minimum <= assumed
    assert abs((1-(1-minimum)**low)*filled-FLOOR-law.debits*DEBIT-EXTRA) < D("1e-43")
    print("Maximum jobs, minimum prime rate, allowable relative decrease %",
          low, float(minimum), round(100*(1-minimum/assumed), 8))


def compare(valuations,bins,equal_bins,remaining,prices):
    initial,retry,fixed,old,primary,gap,_ = prices
    screens = screen_prices(old)
    point = gap*grid.L
    valuation = menu(initial,point,valuations)
    joint = menu(initial-remaining,D(STEP),bins)
    equal = menu(initial-remaining,D(STEP),equal_bins)
    for law in (Terms(),pool.STRESS):
        n0,prior,now = grid.rectangle.quota(79,law,grid.LIVE,extra_debit=EXTRA)
        assert prior < FLOOR <= now
        assert valuation.worst(n0) == initial*n0+point*(3*n0+2_557_519)

        def total(n,amount,*,verbose=True):
            cap = pool.retry_limit(n,reserved=7*grid.SLOTS)
            risks = []
            for mean,severity in ((pool.ONE,1),(pool.TWO,2)):
                first,blocked,_,overflow = grid.recovery.pressure(n,cap,grid.SLOTS,mean,severity)
                risks.append(first+blocked+overflow)
            assert max(risks) < pool.RISK
            if verbose and n != n0:
                print("Worst first, quarantine and overflow risk",round(max(risks),12))
            return (amount+retry*cap+fixed+ORDER_FEE)/YEAR,cap

        old_cost,old_cap = total(n0,valuation.worst(n0))
        old_cost -= D(ORDER_FEE)/YEAR
        target = D("107963.944835") if law == Terms() else D("109068.137837")
        assert abs(old_cost-target) < D("1e-6")
        print("Law, old jobs, old retry cap, non-screen years",law,n0,old_cap,round(old_cost,8))
        worst = total(n0,joint.worst(n0))[0]
        priciest = int(np.partition(bins, len(bins)-n0)[-n0:].sum())
        assert joint.worst(n0) == n0*joint.minimum+joint.increment*priciest
        print("Worst joint list saving, total with upper density",
              round(old_cost-worst,8),round(worst+screens["density"],8))
        print("Maximum valuation-only exposure in years",round(point*(3*n0+2_557_519)/YEAR,8))
        for label,model in (("valuation",valuation),("joint",joint)):
            n,amount = capped(model,law,n0)
            revised,cap = total(n,amount)
            saved = old_cost-revised
            assert saved > 200
            main = amount-n*(initial-primary)
            print("Schedule, retries, saving, primary headroom %, all-in % and speedup",
                  label,cap,round(saved,8),round(100*saved*YEAR/main,8),
                  round(100*saved/(old_cost+screens["density"]),8),
                  round((old_cost+screens["density"])/(revised+screens["density"]),8))
            print("Screen totals", {name: round(revised+price,8) for name,price in screens.items()})
        # Round the published aggregate comparison down by another
        # 0.01 T4-year and deduct the common screen once.
        aggregate = D("110438.10") if law == Terms() else D("111575.84")
        for name, limit in (("original", old_cost), ("worst joint", worst),
                            ("aggregate", aggregate-screens["density"])):
            print("Conditional hazard sensitivity against", name)
            rate_margin(joint, law, n0, limit, total)
        # Set both rates equal to the mixed rate for both the old bill and
        # the revised one. Only the length benefit survives this comparison.
        n,amount = capped(equal,law,n0)
        equal_total,cap = total(n,amount)
        equal_reference = old_cost-point*(3*n0+2_557_519)/YEAR
        print("Equal phase sensitivity, retry cap, saving",cap,round(equal_reference-equal_total,8))


def pilot(values,bins,primes):
    # Include the exact tie-breaking convention when taking half the price list.
    size = len(values)//2
    end = np.bincount(bins).cumsum().searchsorted(size)
    eligible = bins < end
    ties = np.flatnonzero(bins == end)
    eligible[ties[:size-np.count_nonzero(eligible)]] = True
    assert np.count_nonzero(eligible) == size
    eligible[Random(20261221471).sample(range(len(values)),4096)] = False
    frame = values[eligible]
    chosen = Random(20261221479).sample(range(len(frame)),4096)
    sample = frame[chosen].astype("<u8")
    marks = grid.rectangle.pilot(sample,primes,grid.SHIFT)
    assert sha256(sample.tobytes()).hexdigest() == (
        "d694a7b44261827be1440b9db98deb6a1ff8ae4c909b55c09ea8f0997ac6bc4c")
    assert sha256(marks.tobytes()).hexdigest() == (
        "3957358d1120c22783e0c7709a7cc56074bb9b0c1acd86622985d4fdf59a2817")
    radius = sqrt(log(40)/(2*len(marks)))
    for b in (36,40):
        kept = np.count_nonzero((marks == 0) | (marks >= 1 << (b-24)))
        lower = (kept/len(marks)-radius)*len(frame)/size
        print("Pilot bits, frame, kept, lower, target",b,len(frame),kept,lower,.90*32/b)
        assert lower > .90*32/b


def run():
    small()
    with redirect_stdout(None):
        prices = grid.prices()
        mixed,_ = grid.two_term_rates()
    values,primes = inventory()
    valuations = np.bitwise_count((values & -values)-1)
    bins,remaining = price_bins(values,valuations,mixed,prices[5]*grid.L)
    equal_bins,delta = price_bins(values,valuations,mixed,D(0))
    assert delta == remaining
    compare(valuations,bins,equal_bins,remaining,prices)
    pilot(values,bins,primes)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    with localcontext() as ctx:
        ctx.prec = 55
        run()
