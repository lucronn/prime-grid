"""Lower relaxation and feasible integer schedules for the capped GFN chord model."""

from dataclasses import dataclass
from decimal import Decimal as D, localcontext
from itertools import product
import json
from math import ceil, exp, expm1, fsum, log1p, sqrt

import numpy as np

import gfn_bases as base
import gfn_depth_mix as mix
import gfn_screen_replay as timing
from gfn_screen_cap import C0, REPLAY


CMAX = C0+1_610_594
BAND = 64.9765088
REFERENCE = 139_617.695598


@dataclass(frozen=True)
class Terms:
    debits: int = 2
    supply: float = .90
    upper: float = 1.05
    spread: int = 100
    rate: float = 1.
    multiplier: int = 1

    def screen(self, bits):
        return 60+self.multiplier*BAND*((1 << (bits-61))-1)

    def target(self):
        return -log1p(-mix.FLOOR-self.debits*float(base.DEBIT))

    def hazard(self, bits):
        return -log1p(-mix.GAMMA*self.rate*bits/mix.HEIGHT)


@dataclass(frozen=True)
class Plan:
    bits: int
    stage: int
    population: int
    tests: int
    cap: int
    prefix: int


def verify_calibration():
    receipt = timing.RACE/("cuda-"+timing.Trial.name)/timing.ATTEMPT/"report.json"
    assert timing.digest(receipt) == timing.REPORT
    rows = [line.split() for line in json.loads(receipt.read_bytes())["trial"].splitlines()
            if line.startswith("WINDOW ")]
    assert len(rows) == 23
    maxima = max((D(row[5])/(2*int(row[3])), int(row[1])) for row in rows)
    assert maxima[1] == 62 and maxima[0]*(1 << 38)*D("1.25") == D(str(BAND))


def check(archive, plan, law, *, tight=False):
    """Independent decimal scoring with a compensated sum over the actual prefix."""
    b, j = plan.bits, plan.stage
    c, n, k, r = plan.population, plan.tests, plan.cap, plan.prefix
    assert C0 <= c <= CMAX and 0 < n <= k <= c and 61 <= j <= b <= 72
    assert not r or law.debits == 2
    m = D(str(law.supply))*32*c/b
    u = D(str(law.upper))*32*c/j
    scale = D(str(law.rate))
    p = D(str(mix.GAMMA))*scale*b/mix.HEIGHT
    share = D(str(fsum(archive.raw[:r])))/D(str(archive.total))
    remaining = (1-D(".2366")*scale)**share

    def positive(gap, mean):
        return ((gap*gap+law.spread*mean).sqrt()-gap)/2

    def score(tests, cap):
        loss = positive(m-tests, m)
        if cap < c:
            loss += positive(cap-u, u)
        miss = (1-p)**tests
        miss += (1-miss)*loss/tests
        return 1-remaining*miss-law.debits*base.DEBIT

    selected = score(n, k)
    before = score(n, k-1)
    assert selected >= base.FLOOR
    if tight:
        assert before < base.FLOOR
    work = D("2298973.89670126790")+int(c > C0)
    fixed = 60+100*base.YEAR+41*3_045_904
    if c > C0:
        fixed += 82*D("3872501.97204033170")
    fee = D(str(BAND))*law.multiplier
    first, last = 1 << (j-61), 1 << (b-61)
    screen = 60*c+fee*((first-1)*c+(last-first)*k)
    other = D(0)
    if r:
        other = (D("1.01")*int(archive.steps[r])+r*(360525+10+96*1033))*D(".007261895029052734")
        other += 4624*r+(360525+40+7680)*D(".7898870832577813")+11*D("196.405")
    years = (n*work+fixed+screen+other)/base.YEAR
    margin = D(str(REFERENCE))-years
    print("Plan", plan, "debits", law.debits)
    print("Score, prior cap, one fewer test, mean x hazard",
          *(float(z) for z in (selected, before, score(n-1, k), -m*(1-p).ln())))
    print("Years, GFN, screen, fixed, M, percent saved, ratio, max added s per extension",
          *(float(z) for z in (years, n*work/base.YEAR, screen/base.YEAR, fixed/base.YEAR,
                              other/base.YEAR, 100*margin/D(str(REFERENCE)), D(str(REFERENCE))/years,
                              margin*base.YEAR/(c-C0))))
    return float(years)


def lower(archive, law, *, extended, solo, saving=0.):
    """Minimize a lower relaxation over ALL prefix lengths and screen depths."""
    cmax = CMAX if extended else C0
    primary = archive.slot+int(extended)
    # With two prices, the extension credits at most saving*(m0+x)+G*z.
    # On the original-only list every slot is at the lower price.
    if not extended:
        primary -= saving
    credit = saving if extended else 0.
    fixed = 60+100*base.YEAR+41*3_045_904+(82*REPLAY if extended else 0)
    reward = -log1p(-.2366*law.rate)
    assert law.target() > reward
    cost = 1.01*archive.rate*np.diff(archive.steps)+archive.native
    ratios = cost/archive.raw
    assert np.all(ratios[1:] >= ratios[:-1])
    # H intervals permit a separate lower tangent multiplier for each block.
    stop = 0 if solo else mix.COUNT
    starts = np.arange(0, stop+1, 1024)
    ends = np.minimum(starts+1023, stop)
    offers = []
    for b in mix.DEPTHS:
        alpha = law.supply*32/b
        maximum = alpha*cmax
        hazard = law.hazard(b)
        needed = (law.target()-hazard*maximum)/reward
        first = int(archive.share.searchsorted(needed-1e-9))
        mask = ends >= first
        if not mask.any():
            continue
        left = np.maximum(first, starts[mask])
        right = ends[mask]
        q_low = (law.target()-reward*archive.share[right])/hazard
        q_high = (law.target()-reward*archive.share[left])/hazard
        rho = np.expm1(hazard*q_low)/(hazard*q_low)
        roots = np.sqrt(q_low)+np.sqrt(q_high)
        for j in range(61, b+1):
            beta = law.upper*32/j
            increment = law.screen(b)-law.screen(j)
            lam = (law.screen(j)+beta*increment)/alpha

            def coefficient(t):
                x = rho*(primary+lam)-lam+(rho-1)*t-credit
                y = rho*(primary+lam+t)-increment
                return np.sqrt(law.spread*x*(lam+t))+np.sqrt(law.spread*y*increment*beta/alpha)

            t = 0.
            for _ in range(5):
                t = coefficient(t)/(sqrt(maximum)+np.sqrt(q_high))
            g = coefficient(t)
            assert np.all(t*(sqrt(maximum)+np.sqrt(q_high)) <= g*(1+1e-13))
            slope = primary+lam+g/roots
            intercept = g*np.sqrt(q_low*q_high)/roots
            threshold = slope*reward/(hazard*archive.total)
            indices = np.clip(np.searchsorted(ratios, threshold), left, right)
            q = (law.target()-reward*archive.share[indices])/hazard
            bill = fixed+archive.price[indices]+slope*q+intercept-credit*alpha*C0
            index = np.argmin(bill)
            offers.append((float(bill[index]/base.YEAR), b, j, int(indices[index])))
    return min(offers) if offers else None


def candidates(archive, law, b, j, r):
    """Eliminate K and minimize the interior screen bill for each nearby integer n."""
    alpha, beta, a = law.supply*32/b, law.upper*32/j, law.spread/4
    hazard = law.hazard(b)
    needed = law.target()+log1p(-.2366*law.rate)*archive.share[r]
    first = ceil(needed/hazard)
    n = np.arange(first+600, first+7001)
    budget = n*(1-expm1(-needed)/np.expm1(-hazard*n))
    assert np.all((a < budget) & (budget < n-a))
    d = law.screen(b)-law.screen(j)
    lam = (law.screen(j)+beta*d)/alpha
    c = a*beta*d/alpha
    cross = a*(n-a)/(budget-a)
    lo = np.full(len(n), a)
    hi = budget.copy()
    for _ in range(38):
        x = (lo+hi)/2
        gradient = (d-lam-(lam*a*(n-a)+c*cross)/(x-a)**2
                    +c*(n-a-budget+cross)/(budget-x)**2)
        lo = np.where(gradient < 0, x, lo)
        hi = np.where(gradient < 0, hi, x)
    continuous = x*(n-x)/(x-a)/alpha
    options = []
    for delta in (-4, 0, 4):
        count = np.rint(continuous).astype(np.int64)+delta
        m, u = alpha*count, beta*count
        gap = m-n
        y = budget-2*a*m/(np.sqrt(gap**2+4*a*m)+gap)
        assert np.all(y > 0)
        cap = np.minimum(count, np.ceil(u-y+a*u/y).astype(np.int64))
        valid = (count > C0) & (count <= CMAX) & (cap >= n)
        if not valid.any():
            continue
        cost = np.where(valid, (archive.slot+1)*n+law.screen(j)*count+d*cap, np.inf)
        i = int(np.argmin(cost))
        options.append((float(cost[i]), Plan(b, j, int(count[i]), int(n[i]), int(cap[i]), r)))
    assert options
    return min(options, key=lambda pair: pair[0])[1]


def controls():
    cases = 0
    for m, u, n, cap in product(range(2, 9), range(3, 10), range(1, 10), range(1, 10)):
        if m > u or n > cap:
            continue
        a = .125
        x = (sqrt((m-n)**2+4*a*m)-(m-n))/2
        y = (sqrt((cap-u)**2+4*a*u)-(cap-u))/2
        if x+y >= n:
            continue
        for h in (.02, .1, .5):
            miss = exp(-h*n)-expm1(-h*n)*(x+y)/n
            q = -log1p(miss-1)/h
            rho = expm1(h*q)/(h*q)
            assert n >= q+rho*(x+y)-1e-10
            p, lam, d, ratio = 10., 3., 2., u/m
            exact = p*n+lam*m+d*(cap-u)
            bound = (p+lam)*q+2*sqrt((rho*(p+lam)-lam)*lam*a*q)
            bound += 2*sqrt((rho*(p+lam)-d)*d*a*ratio*q)
            assert bound <= exact+1e-10
            cases += 1
    print("Tangent and cost controls", cases)


def main():
    verify_calibration()
    controls()
    data = mix.Archive()
    nominal = Terms()
    single = Terms(debits=1)
    check(data, Plan(70, 65, 4_616_454, 1_838_496, 2_465_517, 35_321), nominal)
    check(data, Plan(70, 65, 4_677_355, 1_865_895, 2_496_465, 0), single, tight=True)
    for law, solo in ((nominal, False), (nominal, True), (single, True)):
        floors = [lower(data, law, extended=extended, solo=solo) for extended in (False, True)]
        print("Original, extension lower bounds with k=0 only", solo, "debits", law.debits, floors)
        floor, b, j, r = floors[1]
        plan = candidates(data, law, b, j, r)
        price = check(data, plan, law, tight=True)
        assert price >= floor
    for multiplier in (1, 2):
        stress = Terms(1, .80, 1.10, 200, .99, multiplier)
        floor, b, j, _ = lower(data, stress, extended=True, solo=True)
        print("Stressed single-debit lower bound", multiplier, floor, b, j)
        price = check(data, candidates(data, stress, b, j, 0), stress, tight=True)
        assert price >= floor


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 55
        main()
