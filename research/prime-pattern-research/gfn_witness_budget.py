"""Fixed-time packing with two GFN witness prices and correlated supply losses."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from itertools import product
import json
from math import ceil, exp, expm1, factorial, fsum, log, log1p, sqrt

from gfn_joint_quota import BAND, C0, CMAX, Plan, Terms, base, lower, mix, verify_calibration
from gfn_tail_replay import STEPS, Trial, measurements, repeat
from mersenne_guarded_replay import RACE, digest


OLD = D("2298974.89670126790")
BENCHMARK = D("135331.34")
RUNS = (
    (Trial, "932f5a09c9284f46ace571f7724290d0",
     "a9cc71db173e557e65d5af91a11428f9be56d66fcb34fdf2069fa79331abfba0"),
    (repeat.Trial, "ae04665d49b549f19eb760eb468e9b7c",
     "83dc0b57f447ccd56a89fe3b6d95e4dda3f6ae583d547fc2ddebcb012a651ec6"),
)


def two_term_rates():
    """Replay the selected two-term phase prices at decimal precision."""
    old = base.archived_rates()["paired"]
    assert D("1.1")*sum(x*n for x, n in zip(old, STEPS))+4625 == OLD
    chosen = [D(0), D(0)]
    for trial, run, sha in RUNS:
        path = RACE/("cuda-"+trial.name)/run/"report.json"
        assert digest(path) == sha
        log = json.loads(path.read_bytes())["trial"]
        measurements(log, trial.identity["odd"])
        for i, phase in enumerate(("MIXED", "PLAIN")):
            rows = [line.split() for line in log.splitlines() if line.startswith(phase+" ")]
            paired, two = ([D(row[col]) for row in rows] for col in (2, 3))
            assert len(rows) == 6 and all(x < y for x, y in zip(two, paired))
            chosen[i] = max(chosen[i], max(two)/1000, old[i]*sum(two)/sum(paired),
                            old[i]*max(two)/max(paired))
    return tuple(chosen)


def premium():
    improved = sum(n*x for n, x in zip(STEPS, two_term_rates(), strict=True))
    saving = OLD-4625-D("1.10")*improved
    assert D("133569.91") < improved/10
    print("Improved work, fast and slow, premium", improved, OLD-saving, OLD, saving)
    return saving


def controls():
    tested = reversed_fail = fractional_fail = 0
    for fast, slow in ((4, 5), (1, 5), (4, 7), (96, 100)):
        delta = slow-fast
        for n in range(1, 9):
            for l, x, y in product(range(n+1), range(8), range(8)):
                budget = n*fast+l*delta
                for u, v in product(range(x+1), range(y+1)):
                    feasible = [i+j for i in range(u+1) for j in range(v+1)
                                if i+j <= n and i*fast+j*slow <= budget]
                    original = min(n, u)
                    filled = original+min(n-original, v, (budget-fast*original)//slow)
                    assert filled == max(feasible)
                    extra = max(0, n-l-u)
                    missed = max(0, n-u-v, (delta*extra+slow-1)//slow)
                    assert n-filled == missed
                    loss = max(0, n-x-y)+x+y-u-v
                    upper = slow*loss+max(0, delta*(n-l-x)+slow)
                    assert slow*missed <= upper
                    expensive = min(n, v, budget//slow)
                    backwards = expensive+min(n-expensive, u, (budget-expensive*slow)//fast)
                    reversed_fail += backwards < filled
                    fractional_fail += slow*missed > slow*loss+delta*max(0, n-l-x)
                    tested += 1
    assert reversed_fail and fractional_fail
    print("Exhaustive allocations, reverse order loss, missing rounding failures",
          tested, reversed_fail, fractional_fail)


def loss(gap, mean, spread):
    radical = sqrt(gap*gap+mean*spread)
    if gap < 0:
        return (radical-gap)/2
    return mean*spread/(2*(radical+gap))


def center(law, b, j, required, saving):
    """Solve the interior first-order equations to locate a small integer neighborhood."""
    a = law.spread/4
    alpha, beta = law.supply*32/b, law.upper*32/j
    m0 = alpha*C0
    slow = float(OLD)
    ratio = saving/slow
    d = law.screen(b)-law.screen(j)
    lam = (law.screen(j)+beta*d)/alpha
    c = a*beta*d/alpha
    h = law.hazard(b)
    n = required/h
    m = n
    y = 800.
    for _ in range(15):
        survival = -expm1(-h*n)
        budget = n*(1+expm1(-required)/survival)
        slope = 1+expm1(-required)*(survival-h*n*exp(-h*n))/survival**2
        w = lam+c/y
        nu = (slow+w)/slope
        x = a+sqrt(a*(n-a)/(nu/w-1))
        nu = (slow+w*x/(x-a))/slope
        m = x*(n-x)/(x-a)
        y = sqrt(c*m/(nu-d))
        z = ratio*sqrt(slow*a*m0/(nu-slow))
        n += (x+y+z-budget)/slope
    l = n-m0+(1-z)/ratio+a*ratio*m0/z
    return round(n), round(m/alpha), round(l)


def search(archive, law, b, j, prefix, saving):
    """Round trial variables and invert the remaining allowance for the cap."""
    alpha, beta = law.supply*32/b, law.upper*32/j
    h = law.hazard(b)
    required = law.target()+log1p(-.2366*law.rate)*archive.share[prefix]
    n0, c0, l0 = center(law, b, j, required, saving)
    ratio = saving/float(OLD)
    m0 = alpha*C0
    best = float("inf")
    answer = None
    steps = (-1200, -250, -40, 0, 40, 250, 1200)
    for n, dc, dl in product(range(n0-35, n0+36), steps, steps):
        count = c0+dc
        if not C0 < count <= CMAX:
            continue
        l = max(0, min(n, count-C0, l0+dl))
        m, u = alpha*count, beta*count
        z = 0. if l == min(n, count-C0) else ratio*loss(m0-n+l-1/ratio, m0, law.spread)
        y = n*(1-expm1(-required)/expm1(-h*n))-loss(m-n, m, law.spread)-z
        if y <= 0:
            continue
        cap = min(count, ceil(u-y+law.spread*u/(4*y)))
        price = n*float(OLD)-(n-l)*saving+law.screen(j)*count+(law.screen(b)-law.screen(j))*cap
        if n <= cap and price < best:
            best = price
            answer = Plan(b, j, count, n, cap, prefix), l
    assert answer is not None
    return answer


def replay(archive, law, plan, l, saving):
    b, j = plan.bits, plan.stage
    c, n, k, prefix = plan.population, plan.tests, plan.cap, plan.prefix
    assert C0 < c <= CMAX and 0 <= l <= min(n, c-C0) and n <= k <= c
    assert law.debits == 2 or prefix == 0
    m0 = D(str(law.supply))*32*C0/b
    m = D(str(law.supply))*32*c/b
    u = D(str(law.upper))*32*c/j
    ratio = saving/OLD
    scale = D(str(law.rate))
    probability = D(str(mix.GAMMA))*b*scale/mix.HEIGHT
    primary_miss = (1-probability)**n
    exponent = D(str(fsum(archive.raw[:prefix])))/D(str(archive.total))
    other_miss = (1-D(".2366")*scale)**exponent
    debit = law.debits*base.DEBIT

    def positive(gap, mean):
        return ((gap**2+law.spread*mean).sqrt()-gap)/2

    x = positive(m-n, m)
    z = ratio*positive(m0-n+l-1/ratio, m0) if l < min(n, c-C0) else D(0)

    def score(cap, added):
        y = positive(cap-u, u) if cap < c else D(0)
        miss = primary_miss+(1-primary_miss)*(x+y+added)/n
        return 1-other_miss*miss-debit

    before, actual = score(k-1, z), score(k, z)
    assert before < base.FLOOR <= actual
    lo, hi = n, k
    while lo < hi:
        mid = (lo+hi)//2
        if score(mid, D(0)) >= base.FLOOR:
            hi = mid
        else:
            lo = mid+1
    assert score(lo, D(0)) >= base.FLOOR and (lo == n or score(lo-1, D(0)) < base.FLOOR)
    incremental = D(str(BAND))*law.multiplier
    charge = 60+incremental*((1 << (j-61))-1)
    extra = incremental*((1 << (b-61))-(1 << (j-61)))
    fixed = D(60+100*base.YEAR+41*3_045_904)+82*D("3872501.97204033170")
    if prefix:
        fixed += (D("1.01")*int(archive.steps[prefix])+prefix*(360525+10+96*1033))*D(".007261895029052734")
        fixed += 4624*prefix+(360525+40+7680)*D(".7898870832577813")+11*D("196.405")
    calendar = (fixed+c*charge+k*extra+n*OLD-(n-l)*saving)/base.YEAR
    common = (fixed+c*charge+lo*extra+n*OLD-(n-min(n, c-C0))*saving)/base.YEAR
    print("Plan, l", plan, l)
    print("Final, overflow, price loss, preceding cap, selected, counterfactual cap and odds",
          float(x), float(positive(k-u, u)), float(z), float(before), float(actual), lo, float(score(lo, D(0))))
    print("Years, all premiums, paired saving %, ratio, reference saving %, ratio, hour, fixed overhead",
          *(float(v) for v in (calendar, common, 100*(1-calendar/common), common/calendar,
             100*(1-calendar/BENCHMARK), BENCHMARK/calendar, calendar+D(3540)/base.YEAR,
             calendar+(n-l)*saving/(11*base.YEAR))))
    return float(calendar)


def retries(delta, minimum, quota):
    """Conservative common incident-rate sensitivity for either witness."""
    import gfn_guarantee as recovery

    path = RACE/"cuda-gfn-product"/recovery.TRIAL/"report.json"
    assert digest(path) == "c35f40ec37d6c19c57b33d8c095963a2bd653d7ef35508941ab691410b25d615"
    prices = tuple(map(float, recovery.measurements(json.loads(path.read_bytes())["trial"])[2:]))
    block, rows, direct = 3276, 9, 5
    work = float((OLD-delta-4625)/D("1.10"))
    old_work = float((OLD-4625)/D("1.10"))
    with redirect_stdout(None):
        base_check = recovery.thresholds(block, direct, work, prices)
    bits = recovery.span_cost(recovery.SPAN, True, block, rows, direct)[2]
    increment = bits*prices[1]/1000
    assert 105*recovery.SPAN < recovery.MIXED <= 106*recovery.SPAN
    five_check = base_check+106*increment
    slack = min(work/10-base_check, old_work/10-five_check)
    assert slack > 0
    check = recovery.cap(block, rows, direct, True, prices)+increment
    retry = recovery.SPAN*max(map(float, base.archived_rates()["paired"]))+check+4625
    # All schedules have B >= nF. Every filled slot releases at least slack,
    # and each unfilled slot below floor(nF/G) frees at least G seconds.
    # Use the least funding and the most attempts across all plans.
    paid = int(minimum*(OLD-delta)//OLD)
    extra = int(slack*paid/retry)
    attempts = quota*318+extra
    tolerance = .0005
    probability = (extra+1)/attempts-sqrt(log(1/tolerance)/(2*attempts))
    assert 0 < probability < 1
    retry_limit = -log1p(-probability)
    limits = [min(retry_limit, (tolerance*factorial(r+1)/attempts)**(1/(r+1)))
              for r in (5, 2)]
    print("Correction bits, charges, slack, retry", 106*bits, base_check, five_check, slack, retry)
    print("Quota, minimum funded units, extra attempts, sufficient means", quota, paid, extra, *limits)


def main():
    verify_calibration()
    controls()
    delta = premium()
    archive = mix.Archive()
    cases = [(Terms(), False), (Terms(), True), (Terms(debits=1), True)]
    for multiplier in (1, 2):
        for debits in (1, 2):
            cases.append((Terms(debits, .80, 1.10, 200, .99, multiplier), debits == 1))
    quotas = []
    for law, solo in cases:
        bounds = [lower(archive, law, extended=extended, solo=solo, saving=float(delta))
                  for extended in (False, True)]
        print("Law, solo, original and extended floors", law, solo, bounds)
        floor, b, j, prefix = bounds[1]
        plan, l = search(archive, law, b, j, prefix, float(delta))
        price = replay(archive, law, plan, l, delta)
        assert price >= floor
        quotas.append(plan.tests)
    retries(delta, min(quotas), max(quotas))


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 55
        main()
