"""Bound total GFN work with unchanged integer job admission and a common retry pool."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext, ROUND_CEILING
from itertools import product
from math import expm1, factorial, log, sqrt

import gfn_coded_pair as pair
import gfn_guarantee as recovery
import gfn_witness_budget as budget
from gfn_checks import SPAN
from gfn_coded_rows import PLANS, RATES, check_bounds
from gfn_joint_rows import MIXED, TOTAL, joint_cost, maximum_correction
from gfn_prepare import L, power


RETRIES = 3_848_014
MAX_JOBS = 1_914_013
SETUP = 4625
YEAR = budget.base.YEAR


def seconds(counts):
    return 10 + sum(n*rate for n, rate in zip(counts, RATES, strict=True))/1000


def joint_nine():
    # At most the last plain interval shrinks. Its cost need not be monotone.
    def charge(size, block, mixed):
        s, p, _ = joint_cost(size, mixed, block)
        return seconds((s,p,(size-1)//block+2,10))

    size = 1_047_776
    assert 106*size >= MIXED and 249*size+69*(size+1) == TOTAL
    assert 332_192_805-249*size-68*(size+1) > 2750
    mixed = charge(size,3100,True)
    plain = charge(size,2750,False)
    longer = charge(size+1,2750,False)
    tail = recovery.cap(2750,9,5,False,RATES)
    assert max(plain,longer) <= tail
    cost = 106*mixed+143*plain+68*longer+tail
    n, rem = divmod(size-1,3100)
    bits = sum(maximum_correction(3100,k,rem+1,n).bit_length() for k in range(9))
    extra = bits*RATES[1]/1000
    return cost, cost+106*extra, max(mixed+extra,tail)


def pair_prices():
    """Checking seconds for full mixed and plain spans and any plain tail."""
    mixed_block, block = 2842, 2444
    mixed = seconds(pair.interval(SPAN,mixed_block,True))
    plain = seconds(pair.interval(SPAN,block,False))
    # Bound two plain tails by allowing both the largest initial gap and
    # the largest possible interior count, even if they cannot coincide.
    n = (SPAN-1)//block
    tail = recovery.cap(block,5,5,False,RATES)
    extra_squares = 12*(n-1)+8+(block+4*n)+(block+3*n)
    extra_products = 6*(n-1)+11+6
    tail += (extra_squares*RATES[0]+extra_products*RATES[1]+2*RATES[3])/1000
    assert plain <= tail and 316*SPAN+block < 332_192_805
    return mixed, plain, tail


def coded_pair():
    mixed, plain, tail = pair_prices()
    cost = 106*mixed+210*plain+2*tail
    mixed_block = 2842
    n, rem = divmod(SPAN-1,mixed_block)
    bounds = [maximum_correction(mixed_block,k,rem+1,n) for k in range(5)]
    bits = sum(c.bit_length() for c in bounds)
    bits += sum(pair.weighted(code,bounds).bit_length() for code in (pair.U,pair.V))
    extra = bits*RATES[1]/1000
    return cost, cost+106*extra, max(mixed+extra,tail)


def maximum(n, premiums, available, fast, slow, cost3, cost5):
    """Exact worst integer mix. Descend until even fractional filling loses."""
    assert 0 < fast < slow and min(cost3,cost5) > 0 and 0 <= premiums <= min(n,available)
    if cost5 < cost3:
        return cost3*n, n, 0
    allowance = n*fast+premiums*(slow-fast)
    last = min(available, n, int(allowance//slow))
    slope = fast*cost5-slow*cost3
    best = (cost3*(n-premiums)+cost5*premiums, n-premiums, premiums)
    if slope > 0:
        for five in range(last,premiums,-1):
            if cost3*allowance+five*slope <= fast*best[0]:
                break
            three = int((allowance-five*slow)//fast)
            assert three+five <= n
            best = max(best, (cost3*three+cost5*five,three,five))
    return best


def controls():
    count = 0
    for n in range(1,9):
        for available in range(n+3):
            for premiums in range(min(available,n)+1):
                for fast,slow in ((4,5),(5,7),(7,10)):
                    allowance = n*fast+premiums*(slow-fast)
                    feasible = [(q,s) for q,s in product(range(n+1),range(available+1))
                                if q+s <= n and q*fast+s*slow <= allowance]
                    for a,b in ((4,4),(4,5),(2,5),(5,6),(fast,slow)):
                        best,q,s = maximum(n,premiums,available,fast,slow,a,b)
                        assert (q,s) in feasible and best == max(i*a+j*b for i,j in feasible)
                        count += 1
    print("Exact integer envelope controls",count)
    for d, total in ((77_137_917,332_192_805),(90_999_999,TOTAL)):
        assert power(d,L).bits()+53*L-2 == total
    assert 105*SPAN < MIXED < 106*SPAN and TOTAL < 318*SPAN
    attempts = 318*MAX_JOBS+RETRIES
    for faults,mean in ((1,.00622298),(2,.000169825)):
        threshold = 5//faults+1
        overload = attempts*mean**threshold/factorial(threshold)
        gap = (RETRIES+1)/attempts+expm1(-mean)
        assert overload <= .0005 and gap >= sqrt(log(2000)/(2*attempts))
        print("Incident size, overload bound, log retry exhaustion bound",
              faults,overload,-2*attempts*gap**2)


def evaluate(plan, premium, fast, checks, retry_primary, stress, primary=None):
    # Round each check envelope upward to an additional microsecond.
    scale = D("1.1") if stress else D(1)
    c3,c5,repeat = [(scale*D(str(x))).quantize(D(".000001"),rounding=ROUND_CEILING)
                    for x in checks]
    if primary is None:
        primary = ((fast-SETUP)/D("1.10"), (budget.OLD-SETUP)/D("1.10"))
    three = SETUP+primary[0]+c3
    five = SETUP+primary[1]+c5
    seconds,q,s = maximum(plan.tests,premium,plan.population-budget.C0,fast,budget.OLD,three,five)
    return seconds+RETRIES*(retry_primary+repeat), q, s


def run():
    controls()
    budget.verify_calibration()
    delta = budget.premium()
    fast = budget.OLD-delta
    retry_primary = SPAN*max(budget.base.archived_rates()["paired"])+SETUP
    original,single = check_bounds(float(fast))
    cases = {"separate":original, "joint":joint_nine(), "single":single, "pair":coded_pair()}
    for name,checks in cases.items():
        print(name,"check seconds, three, five, retry",*checks)
    with redirect_stdout(None):
        archive = budget.mix.Archive()
    for law,plan,premium in PLANS:
        assert plan.tests <= MAX_JOBS
        with redirect_stdout(None):
            baseline = budget.replay(archive,law,plan,premium,delta)
        fixed = D(str(baseline))-(plan.tests*fast+premium*delta)/YEAR
        print("Mersenne prefix, debits, previous years, fixed years",
              plan.prefix,law.debits,baseline,float(fixed))
        reference = None
        for name,checks in cases.items():
            charged,q,s = evaluate(plan,premium,fast,checks,retry_primary,False)
            stressed,_,_ = evaluate(plan,premium,fast,checks,retry_primary,True)
            years = fixed+charged/YEAR
            if name == "separate":
                reference = years
                assert reference < D(str(baseline))
            saved = 100*(1-years/reference)
            stress_years = fixed+stressed/YEAR
            print(name,q,s,"years, matched saving %, speedup, stress years, pass",
                  float(years),float(saved),float(reference/years),float(stress_years),
                  saved >= 1 and stress_years < reference)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    with localcontext() as context:
        context.prec = 55
        run()
