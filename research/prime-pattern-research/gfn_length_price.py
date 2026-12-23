"""Bound the primary work of the mixed GFN plan over all deeper survivor lists."""

from contextlib import redirect_stdout
from decimal import Decimal as D, ROUND_CEILING, localcontext
from hashlib import sha256
import json

import numpy as np

import gfn_compact_replay as compact
import gfn_retry_pool as pool
import gfn_witness_budget as budget
from gfn_coded_rows import PLANS, check_bounds
from gfn_prepare import L, power, prefix
from gfn_tail_replay import STEPS
from mersenne_guarded_replay import RACE
from structure import progression_primes


LAW, PLAN, PREMIUM = PLANS[0]
EXTRA = PLAN.population - budget.C0
LOW, HIGH = 77_137_917, 90_999_999
MARKS = "a61049757dd90d8001ba7001c7b05ebadf70dc352fe64fe4e86a49410bf35437"
FIVE_RUNS = (
    ("five", "e93840bd23864dcf9c59f2c898d5e6f1",
     "616f89897d09f7e1c7f8829e41541eade8803720dafc9dbb7c6d9cfcbc2e1828"),
    ("five-low", "fb1227fa0d4343daae272ce09133ae68",
     "6e1f667d8b07f6608beec2c38b2bde83e1137055ac2d80dd122c3a0fd022b6fb"),
)


def geometric(first, ratio, p):
    values = []
    for _ in range(2048):
        values.append(first)
        first = first*ratio % p
    return np.array(values, dtype=np.uint64)


def inventory():
    """Reproduce the direct census digest via all roots of X^L = -1 modulo p."""
    primes = progression_primes(2*L, 1 << 32)
    assert len(primes) == 44 and min(primes) > HIGH and L == 2048**2
    marks = np.zeros((HIGH-LOW)//2+1, dtype="<u4")
    for p in reversed(primes):
        z = next(x for x in range(2, p) if pow(x, (p-1)//2, p) == p-1)
        w = pow(z, (p-1)//(2*L), p)
        assert pow(w, L, p) == p-1
        # Multiply rows and columns in Z before reduction. Both factors are below 2^32.
        cols = geometric(w*pow(2, -53, p) % p, w*w % p, p)
        rows = geometric(1, pow(w, 4096, p), p)
        for i in range(0, 2048, 128):
            roots = rows[i:i+128, None]*cols
            np.remainder(roots, p, out=roots)
            small = roots[roots <= HIGH]
            hits = small[(small >= LOW) & (small % 2 == 1)]
            marks[(hits-LOW)//2] = (p-1) >> 23
    assert sha256(marks).hexdigest() == MARKS
    three, five = [], []
    for start in range(0, len(marks), 1 << 16):
        batch = marks[start:start+(1 << 16)]
        live = LOW+2*(start+np.flatnonzero(batch == 0).astype(np.uint32))
        three.append(live[live % 3 != 0])
        five.append(live[(live % 3 == 0) & (live % 5 != 0)])
    del marks
    originals, added = np.concatenate(three), np.concatenate(five)
    assert len(originals) == budget.C0 and originals.sum() == 338_440_975_065_647
    assert len(added) == 1_610_594 and added[EXTRA-1] == 82_162_071
    return originals, added[:EXTRA].copy()


def lengths(bases, *, limit=STEPS[0]):
    """Exact floor of L log2(D) by integer Taylor brackets and outward squaring."""
    assert LOW <= int(bases[0]) <= int(bases[-1]) < 1 << 32
    width = 4096
    scale = 10**10
    first = int(bases[0])//width
    anchors = range(first*width, int(bases[-1])+1, width)
    with localcontext() as ctx:
        ctx.prec = 45
        coef = D(L)/D(2).ln()
        guard = D("1e-16")
        constant = np.array([int(coef*D(t).ln()*scale-guard) for t in anchors], dtype=np.int64)
        linear = np.array([int(coef/t*scale-guard) for t in anchors], dtype=np.int64)
        quadratic = np.array([int(coef/(2*t*t)*10**18+guard)+1 for t in anchors], dtype=np.int64)
    result = np.empty(len(bases), dtype=np.int32)
    ambiguous = 0
    for start in range(0, len(bases), 65536):
        batch = bases[start:start+65536]
        i = batch//width-first
        h = (batch % width).astype(np.int64)
        lower = constant[i]+linear[i]*h-(quadratic[i]*h*h+10**8-1)//10**8
        steps = lower//scale
        # The omitted cubic plus all coefficient and division rounding is below 1.5e-6.
        for j in np.flatnonzero(steps != (lower+15000)//scale):
            steps[j] = power(int(batch[j]), L).bits()-1
            ambiguous += 1
        result[start:start+len(batch)] = steps
    assert np.all(result[1:] >= result[:-1]) and result[-1] <= limit
    for j in np.linspace(0, len(bases)-1, 65, dtype=int):
        assert result[j] == power(int(bases[j]), L).bits()-1
    print("Count, mixed step sum, exact fallback count", len(result), result.sum(), ambiguous)
    return result


def five_rates():
    """Recover the confirmed two-term price from the two pinned T4 logs."""
    old = budget.base.archived_rates()["paired"]
    rates = [D(0), D(0)]
    for key, attempt, digest in FIVE_RUNS:
        folder = RACE/("cuda-gfn-compact-"+key)/attempt
        raw = (folder/"report.json").read_bytes()
        assert sha256(raw).hexdigest() == digest
        report = json.loads(raw)
        data = compact.measurements(report, prefix(report["odd"]))
        with redirect_stdout(None):
            assert compact.gate(data, 1, 0, compact.arm_names(key))
        for i, phase in enumerate(data):
            paired, two = phase[:2]
            rates[i] = max(rates[i], max(two)/1000, old[i]*sum(two)/sum(paired),
                           old[i]*max(two)/max(paired))
    return rates


def fixed_seconds():
    """The 35,840-job Mersenne prefix step sum is pinned in gfn_joint_quota.md."""
    assert (PLAN.prefix, PLAN.bits, PLAN.stage, LAW.multiplier) == (35840, 70, 65, 1)
    proof = 60+100*pool.YEAR+41*3_045_904+82*D("3872501.97204033170")
    steps = D("1.01")*11_947_763_616_828+PLAN.prefix*(360525+10+96*1033)
    mersenne = steps*D(".007261895029052734")+4624*PLAN.prefix
    drain = (360525+40+7680)*D(".7898870832577813")+11*D("196.405")
    band = D(str(budget.BAND))
    screen = PLAN.population*(60+15*band)+PLAN.cap*496*band
    return proof+mersenne+drain+screen


def menu_sensitivity(fast, slow, cost3, cost5):
    """Change admission alone. Preserve the original upper bound on shortage."""
    m0 = D(str(LAW.supply))*32*budget.C0/PLAN.bits
    variance = LAW.spread*m0

    def loss(premiums, ratio):
        gap = m0-PLAN.tests+premiums-1/ratio
        return ratio*((gap*gap+variance).sqrt()-gap)/2

    limit = loss(PREMIUM, 1-fast/slow)
    r = 1-cost3/cost5
    value = PLAN.tests-m0+1/r+r*variance/(4*limit)-limit/r
    premiums = int(value.to_integral_value(rounding=ROUND_CEILING))
    assert 0 < premiums <= EXTRA and loss(premiums, r) <= limit < loss(premiums-1, r)
    print("Separate admission sensitivity, premiums, saved years",
          premiums, float((PREMIUM-premiums)*(cost5-cost3)/pool.YEAR))


def exposure(three, five, rates3, rates5, checks, *, compare_menu=False):
    """Use the sorted lengths from lengths() and Decimal seconds per mixed and plain step."""
    if any(not isinstance(x, D) or not x.is_finite() or x <= 0 for x in (*rates3, *rates5)):
        raise ValueError("positive finite Decimal phase rates required")
    if len(three) != budget.C0 or len(five) != EXTRA:
        raise ValueError("expected both full mixed-plan inventories")

    def primary(rates):
        return sum(price*steps for price, steps in zip(rates, STEPS, strict=True))

    fast = D("1.10")*primary(budget.two_term_rates())+pool.SETUP
    slow = budget.OLD
    work = (primary(rates3), primary(rates5))
    retry = pool.SPAN*max(budget.base.archived_rates()["paired"])+pool.SETUP
    cost3, cost5 = [pool.SETUP+p+D(str(c)).quantize(D(".000001"), rounding=ROUND_CEILING)
                    for p, c in zip(work, checks[:2], strict=True)]
    min3 = cost3-rates3[0]*(STEPS[0]-int(three[0]))
    min5 = cost5-rates5[0]*(STEPS[0]-int(five[0]))
    if min5 <= cost3 or min3*slow <= cost5*fast:
        raise ValueError("rates require a fresh maximizing composition calculation")
    before, q, s = pool.evaluate(PLAN, PREMIUM, fast, checks, retry, False, work)
    assert (q, s) == (PLAN.tests-PREMIUM, PREMIUM)
    assert q <= len(three) and s <= len(five)
    d3 = q*STEPS[0]-int(three[-q:].sum())
    d5 = s*STEPS[0]-int(five[-s:].sum())
    saved = d3*rates3[0]+d5*rates5[0]
    original = fixed_seconds()+before
    print("Mixed step reductions", d3, d5)
    print("Previous, revised, saved years, percent, speedup",
          *(float(x) for x in (original/pool.YEAR, (original-saved)/pool.YEAR,
                               saved/pool.YEAR, 100*saved/original, original/(original-saved))))
    if compare_menu:
        menu_sensitivity(fast, slow, cost3, cost5)
    return (original-saved)/pool.YEAR


def run():
    bases3, bases5 = inventory()
    print("First D in longest sets", bases3[PREMIUM-PLAN.tests], bases5[-PREMIUM])
    three, five = lengths(bases3), lengths(bases5)
    rates3, rates5 = budget.two_term_rates(), five_rates()
    fast = budget.OLD-budget.premium()
    single = check_bounds(float(fast))[1]
    for name, checks in (("one code", single), ("two codes", pool.coded_pair())):
        print(name)
        exposure(three, five, rates3, rates5, checks, compare_menu=True)
    shortest3 = (PLAN.tests-PREMIUM)*STEPS[0]-int(three[:PLAN.tests-PREMIUM].sum())
    shortest5 = PREMIUM*STEPS[0]-int(five[:PREMIUM].sum())
    print("Optimistic shortest-list saving", float((rates3[0]*shortest3+rates5[0]*shortest5)/pool.YEAR))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    with localcontext() as context:
        context.prec = 55
        run()
