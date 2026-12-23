"""Project a hard, search-wide retry cap for the shift-48 generalized Fermat grid."""

from contextlib import redirect_stdout
from dataclasses import dataclass
from decimal import Decimal as D, ROUND_CEILING, localcontext
from functools import cache
from itertools import product
import json
from math import comb, factorial

import gfn_guarantee as recovery
import gfn_rectangle as rectangle
import gfn_retry_pool as pool
import gfn_witness_budget as budget
from gfn_bases import FLOOR, L, YEAR, archived_rates
from gfn_bounded_join import BASE
from gfn_checks import SPAN, lengths
from gfn_clipped import AXES, HIGH, LIVE, LOW, SHIFT
from gfn_coded_rows import RATES, check_bounds, single_prices
from gfn_joint_quota import BAND, Terms


LOOKUP_RISK = D("1e-8")
RISK = D(".0005")
ONE = D(".00622298")
TWO = D(".000169825")
STRESS = Terms(2, .80, 1.10, 200, .99)
# Frozen small-mask counts, gated products before confirmations and outward
# confirmation ceilings in thousandths of a call from the preceding studies.
SAMPLES = {
    73: (16430, 440586974, 95252),
    74: (16391, 425406997, 74867),
    75: (16198, 428713972, 62609),
    76: (16482, 424101655, 54895),
    77: (16270, 418566516, 49999),
    78: (16324, 413559891, 46810),
    79: (16367, 404934449, 44682),
    80: (16392, 400914281, 43241),
    81: (16300, 391445069, 42356),
    82: (16323, 386313585, 41751),
}


def screening(bits):
    assert 70 <= bits <= 82
    positions = D("1.05")*((1 << (min(bits, 72)-23))-512)
    for b in range(73, bits+1):
        kept, calls, confirmations = SAMPLES[b]
        ratio = (D(calls)/kept+D(confirmations)/1000)/BASE
        positions += (1 << (b-24))*(D(".25")+D(".80")*ratio)
    return positions*4*D(str(BAND))*AXES/(1 << 38)


def stopping_controls():
    """Stop when all intervals pass or the next retry would exceed the cap."""
    controls = 0
    for n, retries in product(range(1, 7), range(5)):
        attempts = n+retries
        failures = 0
        for stream in product((0, 1), repeat=attempts):
            for i, bad in enumerate(stream, 1):
                successes = i-sum(stream[:i])
                if successes == n or i-successes > retries:
                    break
            assert (successes < n) == (sum(stream) > retries)
            failures += successes < n
            controls += 1
        assert failures == sum(comb(attempts, j) for j in range(retries+1, attempts+1))
    print("Padded incident histories", controls)


def bernstein(jobs, retries, p, *, reserved=0):
    attempts = 318*jobs+retries
    delta = retries-reserved+1-attempts*p
    if delta <= 0:
        return D(0)
    return delta**2/(2*(attempts*p*(1-p)+delta/3))


def overload(jobs, retries, faults):
    attempts = 318*jobs+retries
    single = faults+1
    double = faults//2+1
    return attempts*ONE**single/factorial(single), attempts*TWO**double/factorial(double)


@cache
def retry_limit(jobs, *, reserved=0):
    """Count all started attempts, withholding reserved retries from the incident budget."""
    assert 0 <= reserved < pool.RETRIES
    # All calculations run in the 55-digit context. Check ample rounding margins.
    p = 1-(-ONE).exp()
    target = -RISK.ln()
    low, high = reserved, pool.RETRIES
    while high-low > 1:
        mid = (low+high)//2
        if bernstein(jobs, mid, p, reserved=reserved) >= target:
            high = mid
        else:
            low = mid
    assert bernstein(jobs, low, p, reserved=reserved) < target-D("1e-25")
    assert bernstein(jobs, high, p, reserved=reserved) > target+D("1e-25")
    attempts = 318*jobs+high
    q = D(high-reserved+1)/attempts
    divergence = q*(q/p).ln()+(1-q)*((1-q)/(1-p)).ln()
    assert q > p and attempts*divergence > target
    assert max(overload(jobs, high, 5)) < RISK
    return high


def tails(block):
    lo, hi = (rectangle.width(d, 2, SHIFT)-2 for d in (LOW, HIGH))
    assert 316*SPAN+block < lo <= hi < 318*SPAN
    assert hi == rectangle.HEIGHT-2
    assert 125*SPAN < hi-SHIFT*L+1 < 126*SPAN
    assert lo-SHIFT*L+1 > 124*SPAN
    for total in [lo, hi, *(317*SPAN+i for i in range(block+2))]:
        sizes = list(lengths(total, block))
        assert sizes[:316] == [SPAN]*316 and len(sizes) <= 318
        assert sum(sizes) == total and block < min(sizes) <= max(sizes) <= SPAN


def upward(seconds):
    return D(str(seconds)).quantize(D(".000001"), rounding=ROUND_CEILING)


@dataclass(frozen=True)
class Checks:
    name: str
    initial: D
    repeat: D


def envelope(name, rates, spans=126):
    mixed, plain, tail = rates
    assert mixed >= plain and tail >= plain
    return Checks(name, upward(spans*mixed+(316-spans)*plain+2*tail), upward(max(mixed, tail)))


def schedules(fast):
    for block in (3276, 2372, 2444):
        tails(block)

    def interval(active):
        s, m, _ = recovery.span_cost(SPAN, active, 3276, 9, 5)
        return pool.seconds((s, m, (SPAN-1)//3276+2, 10))

    separate = (interval(True), interval(False), recovery.cap(3276, 9, 5, False, RATES))
    single = single_prices()[:3]
    pair = pool.pair_prices()
    old, one = check_bounds(float(fast))
    cases = [("Nine", separate, old), ("One", single, one), ("Two", pair, pool.coded_pair())]
    checks = []
    for name, rates, previous in cases:
        assert envelope(name, rates, 106).initial == upward(previous[0])
        current = envelope(name, rates)
        checks.append(current)
        print(name, "current initial and retry seconds", current.initial, current.repeat)
    return checks


@dataclass(frozen=True)
class Prices:
    fast: D
    fixed: D
    retry: D

    def split(self, checks, stress=False):
        charge = D("1.10") if stress else D(1)
        main = (self.fast-pool.SETUP)/D("1.10")
        initial = main+pool.SETUP+self.fast/100+charge*checks.initial
        repeat = pool.SETUP+D("1.05")*(self.retry+charge*checks.repeat)
        return initial, repeat


def receipts():
    fast, fixed = rectangle.prices(SHIFT)
    with redirect_stdout(None):
        path = budget.RACE/"cuda-gfn-product"/recovery.TRIAL/"report.json"
        rates = recovery.measurements(json.loads(path.read_bytes())["trial"])[2:]
        assert tuple(map(float, rates)) == RATES
        mixed, plain = budget.two_term_rates()
    steps = rectangle.HEIGHT-SHIFT*L-1
    shifted = steps*mixed+(SHIFT*L-1)*plain
    assert shifted < (fast-pool.SETUP)/D("1.10")
    retry = SPAN*max(archived_rates()["paired"])
    print("Shifted main only, retained main, max retry before setup", shifted,
          (fast-pool.SETUP)/D("1.10"), retry)
    return Prices(fast, fixed, retry)


@cache
def terms(bits, law):
    jobs, previous, score = rectangle.quota(bits, law, LIVE, extra_debit=LOOKUP_RISK)
    assert previous < FLOOR <= score
    return jobs, previous, score


def total(prices, checks, bits=78, law=Terms(), *, old_pool=False, stress=False):
    jobs, _, _ = terms(bits, law)
    retries = pool.RETRIES if old_pool else retry_limit(jobs)
    initial, retry = prices.split(checks, stress)
    return (jobs*initial+retries*retry+screening(bits)+prices.fixed)/YEAR


def run():
    stopping_controls()
    prices = receipts()
    cases = schedules(prices.fast)
    assert max(overload(pool.MAX_JOBS, pool.RETRIES, 5)) < RISK
    for law in (Terms(), STRESS):
        jobs, previous, score = terms(78, law)
        retries = retry_limit(jobs)
        print("Jobs, adjusted scores, retry cap", jobs, round(previous, 13), round(score, 13), retries)
        print("Adjacent Bernstein exponents", *(float(bernstein(jobs, j, 1-(-ONE).exp()))
                                               for j in (retries-1, retries)))
        print("Five-fault overload", *(float(x) for x in overload(jobs, retries, 5)))
        flat = (jobs*prices.fast*D("1.01")+prices.fixed+screening(78))/YEAR
        reference = total(prices, cases[0], law=law)
        print("Flat reserve, years screening, fixed", float(flat), float(screening(78)/YEAR),
              float(prices.fixed/YEAR))
        for check in cases:
            old_pool = total(prices, check, law=law, old_pool=True)
            central = total(prices, check, law=law)
            stressed = total(prices, check, law=law, stress=True)
            best = min((total(prices, check, b, law), b) for b in range(70, 83))
            saving = 100*(1-central/reference)
            print(check.name, "old pool, new pool, check stress, best depth, saving %, speedup, pass",
                  *(round(x, 6) for x in (old_pool, central, stressed)), best[1], round(saving, 6),
                  round(reference/central, 7), saving >= 1 and stressed < reference)
            if check == cases[-1]:
                initial, repeat = prices.split(check)
                print("Years for initial, retries, saving % vs flat, vs 128882.35",
                      *(round(x, 7) for x in (jobs*initial/YEAR, retries*repeat/YEAR,
                                               100*(1-central/flat), 100*(1-central/D("128882.35")))))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    with localcontext() as context:
        context.prec = 55
        run()
