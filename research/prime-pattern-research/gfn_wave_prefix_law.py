"""Test the first-admissible-prime comparison under prefix calibration."""

from contextlib import redirect_stdout
from dataclasses import replace
from decimal import Decimal as D, localcontext
from functools import cache
from hashlib import sha256
from itertools import combinations_with_replacement, permutations, product
from math import exp, prod

from flint import ctx

import gfn_wave_quantile as ranks
import gfn_wave_shared as shared
from gfn_wave_final import DAY, HEIGHT, checkpoints, width


BITS = (1, 2, 4, 8)
MASKS = range(16)
BASE = (.08, .06, .04, .02)
PI = (.09, .09, .02, 0.)
CUT = D("5e-8")
ERROR = D("1e-9")
GROUP = D("2.2e-6")
OLD = (
    shared.Reference(D(1), D(".500088250030704"), 1569772, 3127114,
                     825148097280, 8196297, D("112729.0328480757")),
    shared.Reference(D(".99"), D(".500088407581535"), 1585636, 3158640,
                     828444956368, 8245653, D("113852.3759929875")),
)


def admission(mask, costs, budget, cap):
    paid = 0
    feasible = []
    for bit, cost in zip(BITS, costs, strict=True):
        fits = cost <= budget and paid.bit_count() < cap
        feasible.append(fits)
        if fits and mask & bit:
            budget -= cost
            paid |= bit
    return paid, feasible


def hit(mask, rates):
    return 1-prod(1-x for bit, x in zip(BITS, rates, strict=True) if bit & mask)


@cache
def rule(budget, cap):
    masks = [admission(mask, (1, 2, 3, 4), budget, cap) for mask in MASKS]
    assert all(flags == sorted(flags, reverse=True) for _, flags in masks)
    return [pair[0] for pair in masks], [sum(pair[1]) for pair in masks]


@cache
def augmented(mask, budget, cap):
    paid, lengths = rule(budget, cap)
    total = 0
    for marks in MASKS:
        mass = prod(b if marks & bit else 1-b for bit, b in zip(BITS, BASE, strict=True))
        if marks & paid[marks | mask]:
            total += mass
    assert abs(total-hit((1 << lengths[mask])-1, BASE)) < 1e-14
    return total


def integrated(rows, counts, errors):
    s = [n/4 for n in counts]
    q = [p/x for p, x in zip(PI, s, strict=True)]
    v = [b/(x+b*(1-x)) for b, x in zip(BASE, s, strict=True)]
    assert max(q+v) <= 1
    eps = [x/4 for x in errors]
    left = (1+sum(PI))*sum(w*x for w, x in zip(q, eps, strict=True))
    right = sum(w*x for w, x in zip(v, eps, strict=True))
    failures = 0
    for budget, cap in product((3, 7), range(1, 5)):
        paid, lengths = rule(budget, cap)
        actual = sum(hit(paid[m], q) for m in rows)/4
        forced = sum(hit((1 << lengths[m])-1, PI) for m in rows)/4
        marked = sum(augmented(m, budget, cap) for m in rows)/4
        # Average the surrogate over all independent marking flags.
        surrogate = sum(conditional(m, budget, cap, tuple(v)) for m in rows)/4
        failures += actual+1e-12 < forced
        assert actual+left+1e-12 >= forced >= marked-1e-12
        assert abs(marked-surrogate) <= right+1e-12
        assert actual+left+right+1e-12 >= surrogate
    return failures


@cache
def conditional(mask, budget, cap, v):
    paid = rule(budget, cap)[0]
    return sum(prod(b if marks & bit else 1-b for bit, b in zip(BITS, BASE, strict=True))
               *hit(paid[marks | mask], v) for marks in MASKS)


def gate_cost(pair):
    # Numerator in quarters of the sum of actual and independent joint strikes.
    costs = []
    for bit in BITS:
        strikes = [15 ^ m for m in pair]
        count = sum(bool(m & bit) for m in strikes)
        joint = sum(m.bit_count()-1 for m in strikes if m & bit)
        others = sum(m.bit_count() for m in strikes)-count
        costs.append(2*joint+count*others)
    return costs


def check_columns():
    pairs = list(combinations_with_replacement(MASKS, 2))
    costs = {pair: gate_cost(pair) for pair in pairs}
    controls = tested = failed = 0
    for x, y in product(pairs, repeat=2):
        rows = [a & b for a, b in product(x, y)]
        counts = [sum(bool(m & bit) for m in rows) for bit in BITS]
        errors = [a+b for a, b in zip(costs[x], costs[y], strict=True)]
        for bit, n, error in zip(BITS, counts, errors, strict=True):
            differences = {}
            for row in rows:
                key = row & ~bit
                differences[key] = differences.get(key, 0)+4*bool(row & bit)-n
            assert sum(differences.values()) == 0
            assert sum(max(0, v) for v in differences.values()) <= 4*error
            controls += 1
        if min(counts):
            failed += integrated(rows, counts, errors)
            tested += 8
    assert failed
    # Equal total mass leaves all of it beyond the first paid job.
    assert abs(sum(BASE)-sum(PI)) < 1e-14
    assert hit(1, (0., 0., 0., sum(BASE))) == 0 < hit(1, BASE)
    assert admission(0, (3, 1, 4, 4), 2, 4)[1] == [False, True, False, False]
    print("Two-gate laws, row distances, positive-supply checkpoints, failed decouplings",
          len(pairs)**2, controls, tested, failed)


def group_control():
    tested = biased = 0
    b = .025
    orders = list(permutations(range(4)))
    for live in range(1, 16):
        n = live.bit_count()
        for r in range(1, n+1):
            for rates in ((b,)*4, (.1, 0, 0, 0), (.01, .05, 0., .04)):
                misses = []
                for order in orders:
                    miss, count = 1., 0
                    for i in order:
                        miss *= 1-rates[i]
                        count += bool(live & (1 << i))
                        if count == r:
                            break
                    misses.append(miss)
                mean = sum(misses)/len(orders)
                upper = exp(-r*sum(rates)/(n+1))+sum(rates)**2/(8*(n+2))
                assert mean <= upper+1e-13
                reference = sum(prod(1-b for _ in range(length(order, live, r)))
                                for order in orders)/len(orders)
                assert mean <= reference+b+4*b*b/(2*(1-b))+(4*b)**2/24+1e-13
                biased += mean > reference+1e-12
                tested += 1
    assert biased
    print("Group averages, stopping bias examples", tested, biased)


def length(order, live, r):
    for j, i in enumerate(order, 1):
        r -= bool(live & (1 << i))
        if not r:
            return j
    raise ValueError("too few live rows")


def constants(counts, widths):
    n = counts[-1]
    step = max(y-x for x, y in zip((0, *counts[:-1]), counts, strict=True))
    assert step <= 13600 and n == 3129803
    max_b = D("4.24e-7")
    assert D("1.781072417990198")*79/(HEIGHT-widths[0]) < max_b
    tail = D(".101087296434")+D(".008053088075")+D(1)/(2*((1 << 55)-1))
    assert tail < D(".11")
    inverse = D(".11").exp()
    eta = D(2*n+34912)/((1 << 55)-1)
    mass = n*max_b
    dependence = eta*mass*(2+mass)*inverse
    loss = max_b*(inverse-1)
    assert dependence < ERROR and loss < CUT
    assert (D(widths[-1])/HEIGHT)**2/2 > CUT+D("1e-8")
    spread = max_b-D("1.781072417990198")*79/(HEIGHT-widths[-1])
    amgm = n*spread**2/(8*(1-max_b)**2)
    assert dependence+amgm < ERROR
    random_loss = n*max_b**2/(2*(1-max_b))+max_b+(13600*max_b)**2/24+D(n)/2**64
    assert random_loss < GROUP
    print("Max size, eta, error, log loss, AM-GM, grouped loss", step,
          *(f"{x:.13E}" for x in (eta, dependence, loss, amgm, random_loss)))


def prices(ref, counts, widths, rates, groups, bill):
    base = shared.Campaign(ref.density, ref.jobs, ref.jobs, ref.retries, ref.required,
                           ref.width, 3*ref.jobs, ref.blocks, bill)
    assert abs(base.price(*shared.RATES).total+4*DAY-ref.total) < D("1e-8")
    shift = D("1e-8")
    cap = ref.jobs
    costs, rows = checkpoints(cap)
    assert costs[0] == ref.retries
    p = shared.final.campaign.budget.models.prime_rate(ref.density)
    offset = D("-.5") if ref.density == 1 else D("-.25")
    original, goals, _, _, _ = shared.score(cap, rates, ref.density, offset, counts, widths)
    assert original >= ref.required and width(cap, goals, widths) == ref.width
    available = shared.P*cap-ref.width
    assert available >= rows[-1][0]*(shared.P-widths[-1])
    assert (shared.final.INTERCEPT+shared.final.SLOPE*shared.final.MAX_A)/2+widths[0]/HEIGHT+shift < shared.final.DUMMY
    gains = []
    for k, _, exposure in rows:
        tilt = (exposure+width(k, goals, widths)/HEIGHT)/k
        assert 0 < tilt < tilt+shift < shared.final.DUMMY
        q = p*tilt.exp()
        gain = (1-q)**k-(1-q*shift.exp())**k
        assert gain > ERROR
        gains.append(gain)
    print("Density, earliest compulsory prefix, min curvature gain", ref.density,
          rows[-1][0], f"{min(gains):.13E}")
    for grouped in (False, True):
        risk = ERROR+(GROUP if grouped else 0)
        test = replace(ref, density=ref.density*(-CUT).exp(), required=ref.required+risk)
        selected, prior, best, maximum = shared.crossing(
            test, rates, base, groups, counts, widths, radius=24)
        plan, chosen, _, _, _, _ = selected
        total = plan.price(*shared.RATES).total+(4+int(grouped))*DAY
        assert prior-risk < ref.required <= plan.score-risk and total-ref.total < 1
        print("Grouped, cap, maximum and selected offsets, bits, blocks, retries",
              grouped, plan.jobs, maximum, chosen, plan.width, plan.high, plan.retries)
        print("Prior, maximum, selected, total and increase",
              *(round(x, 16) for x in (prior-risk, best-risk, plan.score-risk)),
              round(total, 10), round(total-ref.total, 10))
    single(ref, base, counts[-1], widths[-1], rates[-1], groups)


def single(ref, base, size, credit, rate, groups):
    """One random permutation, constant price ceiling and no width gain in the odds."""
    p = shared.final.campaign.budget.models.prime_rate(ref.density)*(-CUT).exp()
    a = p*shared.final.DUMMY.exp()
    risk = (shared.final.RECOVERY.RESIDUAL+shared.final.campaign.budget.TAIL+D("1e-19")
            +shared.final.campaign.pool.DEBIT+shared.final.mass.DEBIT+shared.final.DEBIT
            +shared.final.EXTRA_RISK+shared.EXTRA+D("1e-30")+ERROR+GROUP)
    low, high = 1569000, 1600000
    minimum = low-max(shared.final.RECOVERY.GAPS)
    assert (D(size)*D("4.24e-7"))**2/(8*(minimum+2)) < (13600*D("4.24e-7"))**2/24

    def compare(cap):
        costs, rows = checkpoints(cap)
        gap = size*rate-cap
        hinge = ((gap**2+size*shared.final.VARIANCE).sqrt()-gap)/2
        score = -risk
        for k, weight, exposure in rows:
            assert 0 < exposure < shared.final.DUMMY*k
            score += weight*max(shared.hit_bounds(k, p, a, exposure, hinge, D(0)))
        return score, costs, hinge

    assert compare(low)[0] < ref.required <= compare(high)[0]
    while high-low > 1:
        mid = (low+high)//2
        if compare(mid)[0] < ref.required:
            low = mid
        else:
            high = mid
    score, (retries, slow), loss = compare(high)
    prior = compare(low)[0]
    assert prior < ref.required <= score
    plan = replace(base, intended=high, jobs=high, retries=retries, score=score,
                   width=credit*high, low=3*high, high=shared.final.wave.upper_blocks(high, groups))
    price = plan.price(*shared.RATES)
    total = price.total+5*DAY
    extra = total-ref.total
    print("Single cap, width, blocks, retries, slow, expected loss", high, plan.width,
          plan.high, retries, slow, round(loss, 10))
    print("Prior, selected, initial, retries, total, additional years, %, under .4%",
          round(prior, 16), round(score, 16), round(price.primary, 10), round(price.retries, 10),
          round(total, 10), round(extra, 10), round(100*extra/ref.total, 9), extra < ref.total/250)


def study():
    check_columns()
    group_control()
    with redirect_stdout(None):
        shared.final.wave.certify()
        witness = shared.prefix_floors()
        bill = replace(shared.tariff(4, shared.carry.prices()), screen=shared.SCREEN)
    counts = [m for m, _ in ranks.ranks(ranks.SUBDIVISIONS)]
    rates = ranks.floors(counts, witness)
    raw = ranks.DATA.read_bytes()
    assert sha256(raw).hexdigest() == "3214cc23807e2a86dbf873e98914850d625966e7342af0af911b6fdf49659da6"
    widths = [int(HEIGHT)-1-ranks.length(16*int(d)) for d in raw.split()]
    assert tuple(widths[31::32]) == shared.WIDTHS
    constants(counts, widths)
    groups = [shared.final.limits(t) for t in (1642053, 1062879, 587870, 236528, 83482, 23780)]
    for ref in OLD:
        prices(ref, counts, widths, rates, groups, bill)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    with localcontext() as decimal, ctx.workprec(192):
        decimal.prec = 60
        study()
