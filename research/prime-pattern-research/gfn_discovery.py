"""Two direct interval checks, protecting the first prime and replaying apparent hits."""

from contextlib import redirect_stdout
from decimal import Decimal as D, ROUND_CEILING, localcontext
from math import factorial

import gfn_length_price as lengths
import gfn_retry_pool as pool
from gfn_coded_rows import RATES
from gfn_guarantee import cap
from gfn_joint_rows import maximum_correction, rhs_cost
from gfn_tail_replay import STEPS


INTERVALS = 318
ATTEMPTS = 8
RESERVE = 80
WORST_EXTRA = RESERVE*INTERVALS*(ATTEMPTS-1)
GENERIC = D("3872501.97204033170")
MIXED, PLAIN = 1584, 1537


def binomial_tail(trials, prob, threshold):
    """KL bound, valid for sequential conditional probabilities at most prob."""
    rate = D(threshold)/trials
    assert 0 < prob < rate < 1
    divergence = rate*(rate/prob).ln() + (1-rate)*((1-rate)/(1-prob)).ln()
    return (-trials*divergence).exp()


def risks(extra, *, jobs=pool.MAX_JOBS, retries=pool.RETRIES):
    attempts = jobs*INTERVALS+retries+extra
    # A contaminated checkpoint can cause clean retries. In the tight case
    # reserve seven per preceding accepted overload inside the existing pool.
    incident_limit = retries if extra else retries-RESERVE*(ATTEMPTS-1)
    assert extra in (0,WORST_EXTRA)
    for severity, mean in ((1,D(".00622298")), (2,D(".000169825"))):
        p = 1-(-mean).exp()
        threshold = 2//severity+1
        q = mean**threshold/factorial(threshold)
        first = INTERVALS*ATTEMPTS*q
        overflow = binomial_tail(attempts,q,RESERVE+1)
        blocked = jobs*INTERVALS*p**ATTEMPTS
        retry = binomial_tail(attempts,p,incident_limit+1)
        assert first+overflow+blocked < D(".0005") and retry < D(".0005")
        print("Attempts, severity, first, overflow, consecutive, retry log10",
              attempts,severity,float(first),float(overflow),float(blocked),
              float(retry.log10()))


def interval(block, mixed):
    """One full interval with two direct joint rows and one spare product."""
    n, remainder = divmod(pool.SPAN-1,block)
    first = remainder+1
    assert n >= 1 and block >= 29
    squares, products, bits = n-1, 2*(n-1)+1, 0
    for k in (0,1):
        upper = maximum_correction(block,k,first,n) if mixed else 0
        s, p = rhs_cost(block,k,first+k*n,upper,True)
        squares += s
        products += p
        bits += upper.bit_length()
    counts = (squares,products,n+2,3)
    return pool.seconds(counts), bits*RATES[1]/1000, counts, bits


def optimize():
    """Relax max(mixed-five, plain-tail) to mixed-five, then verify equality."""
    jobs = lengths.PLAN.tests
    mixed, plain = [], []
    for block in range(1000,3501):
        base, extra, _, _ = interval(block,True)
        regular = interval(block,False)[0]
        tail = cap(block,2,2,False,RATES)
        assert regular <= tail
        cost = 106*(jobs*base+lengths.PREMIUM*extra)
        mixed.append((cost+(pool.RETRIES+WORST_EXTRA)*(base+extra),block,base+extra))
        plain.append((jobs*(210*regular+2*tail),block,tail))
    _, b, retry = min(mixed)
    _, c, tail = min(plain)
    assert retry >= tail and (b,c) == (MIXED,PLAIN)
    print("Optimal integer spacings on grid, full retry bound, plain cap",b,c,retry,tail)


def checks(full):
    assert full in (106,126)
    mixed, extra, *details = interval(MIXED,True)
    plain, _, *other = interval(PLAIN,False)
    tail = cap(PLAIN,2,2,False,RATES)
    assert 316*pool.SPAN+PLAIN < 332_192_805 < sum(STEPS) < INTERVALS*pool.SPAN
    assert plain <= tail
    print("Full mixed, plain, tail, correction premium",mixed,plain,tail,extra)
    print("Mixed and plain operation counts and correction bits",details,other)
    cost = full*mixed+(316-full)*plain+2*tail
    return cost, cost+full*extra, max(mixed+extra,tail), max(mixed,tail)


def ceiling(seconds):
    return D(str(seconds)).quantize(D(".000001"),rounding=ROUND_CEILING)


def mixed_plan():
    inventory = lengths.inventory()
    inputs = [lengths.lengths(bases) for bases in inventory]
    rates = lengths.budget.two_term_rates(), lengths.five_rates()
    bounds = checks(106)[:3]
    print("Checks, three, five, retry", *map(ceiling,bounds))
    with redirect_stdout(None):
        old = lengths.exposure(*inputs,*rates,pool.coded_pair())
    assert abs(old-D("128882.346245")) < D(".000001")
    retry = pool.SPAN*max(lengths.budget.base.archived_rates()["paired"])+pool.SETUP
    for scale in (D(1),D("1.2")):
        prices = [scale*D(str(x)) for x in bounds]
        with redirect_stdout(None):
            updated = lengths.exposure(*inputs,*rates,prices)
        updated += 2*RESERVE*scale*GENERIC/pool.YEAR
        conservative = updated+WORST_EXTRA*(retry+ceiling(prices[2]))/pool.YEAR
        assert conservative < old and (scale > 1 or conservative <= D(".98")*old)
        print("Mixed scale, previous, conservative, saved, percent, speedup, tighter",
              scale,*(float(x) for x in (old,conservative,old-conservative,
                       100*(1-conservative/old),old/conservative,updated)))


def matched_clipped(prices, direct, generic):
    """Match the seven-row absolute premium and cap rule on both supply scenarios."""
    import gfn_clipped_pool as clipped_pool

    clipped_pool.tails(PLAIN)
    seven = clipped_pool.schedules(prices.fast)[-1]
    reserved = RESERVE*(ATTEMPTS-1)
    for law in (clipped_pool.Terms(), clipped_pool.STRESS):
        jobs, _, score = clipped_pool.terms(78, law)
        limit = clipped_pool.retry_limit(jobs, reserved=reserved)
        risks(0, jobs=jobs, retries=limit)
        reference = clipped_pool.total(prices, seven, law=law)
        print("Matched jobs, score, direct cap, seven years",
              jobs, float(score), limit, float(reference))
        for stress in (False, True):
            initial, repeat = prices.split(direct, stress)
            confirmations = 2*RESERVE*generic*(D("1.10") if stress else D(1))
            fixed = prices.fixed+clipped_pool.screening(78)
            years = (jobs*initial+limit*repeat+confirmations+fixed)/pool.YEAR
            assert years < reference and (stress or years <= D(".98")*reference)
            print("Check stress, initial, repeat, years, saved %, speedup vs central seven",
                  stress, *(float(x) for x in (initial, repeat, years,
                                              100*(1-years/reference), reference/years)))


def clipped_plan():
    """Substitute the new check and retry charges in the shift-48 sensitivity."""
    import gfn_clipped as clipped
    import gfn_clipped_pool as clipped_pool
    import gfn_rectangle as rect

    with redirect_stdout(None):
        prices = clipped_pool.receipts()
    fast = prices.fast
    n, previous, score = rect.quota(78,rect.Terms(),clipped.LIVE)
    assert n == 1_682_284 and previous-D("1e-8") < rect.FLOOR <= score-D("1e-8")
    m = rect.HEIGHT-clipped.SHIFT*rect.L-1
    assert 125*pool.SPAN < m <= 126*pool.SPAN
    rates = lengths.budget.two_term_rates()
    primary = (fast-pool.SETUP)/D("1.10")
    assert rates[0]*m+rates[1]*(sum(STEPS)-m) <= primary
    square, product = map(lambda x: D(str(x)), RATES[:2])
    generic = D("1.10")*(sum(STEPS)*square+m*product)/1000+4624
    cost, _, _, retry_check = checks(126)
    old = D("121671.59")  # Rounded total including the tag confirmation charge.
    slowest = max(lengths.budget.base.archived_rates()["paired"])
    for premium in (D("1.01"), D("1.05")):
        slot = premium*(pool.SETUP+primary+ceiling(cost))
        retry = pool.SETUP+pool.SPAN*slowest*D("1.05")+premium*ceiling(retry_check)
        updated = old+(n*(slot-fast*D("1.01"))+pool.RETRIES*retry+2*RESERVE*generic)/pool.YEAR
        conservative = updated+WORST_EXTRA*retry/pool.YEAR
        print("Clipped premium, slot, retry, generic, conservative, percent, speedup, tighter",
              premium,*(float(x) for x in (slot,retry,generic,conservative,
                            100*(1-conservative/old),old/conservative,updated)))
    direct = clipped_pool.Checks("Direct pair", ceiling(cost), ceiling(retry_check))
    matched_clipped(prices, direct, generic)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    with localcontext() as ctx:
        ctx.prec = 55
        ctx.Emin = -10000000
        for extra in (WORST_EXTRA,0):
            risks(extra)
        optimize()
        mixed_plan()
        clipped_plan()
