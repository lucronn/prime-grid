"""Measure exact work invariants and field capacity for three forms of the same targets."""

from argparse import ArgumentParser
from collections import Counter
from contextlib import redirect_stdout
from dataclasses import replace
from decimal import Decimal, localcontext
from fractions import Fraction as F
from hashlib import sha256
from itertools import accumulate
from math import prod
from pathlib import Path

from flint import ctx, fmpz
import gmpy2 as mp
import numpy as np

import gfn_family_four_step_margin as prices
import gfn_midpoint_guard as guard
from gfn_discovery_parity_check import GUARD, RATIO
from gfn_doubled_order import component
from gfn_family_four_even_census import REFERENCE, sizes
from gfn_family_four_even_order import load
from structure import progression_primes


BALANCED = 596_303_557_241
PUBLIC = 589_504_501_903
PREFIX = "6d2a3dddff779ed294fc8f2f1af095058a48ddafa7d69bfed9468c6a2d7bb7e1"
HEAD = (1 << 20)+1
SIGNED = 1_103_626_241
WIDTHS = (20, 21, 22)


def base(z, s):
    assert s in WIDTHS
    return (2*z*z)**(1 << (22-s))


def proof(z, full):
    odd = z//(z & -z)
    parts = [component(int(p), 37) for p, _ in fmpz(odd).factor()]
    w = prod(parts)
    assert odd**16 % w == 0
    if full:
        for s in WIDTHS:
            radix = base(z, s)
            for direction in (mp.RoundDown, mp.RoundUp):
                with mp.context(precision=HEAD+160, round=direction):
                    value = mp.mpfr(radix)**(1 << s)/(2*w)
                    word, offset = value.as_mantissa_exp()
                    assert word.bit_length()+offset-1 == 332_333_359
                    bits = (word >> (word.bit_length()-HEAD)).digits(2)
                    assert sha256(bits.encode()).hexdigest() == PREFIX
                    assert tuple(bits[i:i+1584].count("1") for i in (29, 1613)) == (800, 812)
    # Keep a complete W at reduced length, where all three layouts are exact.
    direct = (4*z**4)**16
    exponent = direct//(2*w)
    assert 2*w*exponent == direct
    expected = pow(3, direct//2, direct+1)
    assert pow(3, exponent*2, direct+1) != pow(3, exponent, direct+1)
    sides = [pow(3, direct//(2*p), direct+1) for p in parts]
    for s in WIDTHS:
        radix = base(z, s)
        length = 1 << (s-17)
        twos = (radix & -radix).bit_length()-1
        prefix = (radix >> twos)**length//w
        suffix = twos*length-1
        assert prefix % 2 == 1 and prefix << suffix == exponent
        modulus = radix**length+1
        assert modulus == direct+1
        h = pow(3, prefix, modulus)
        for _ in range(suffix):
            h = h*h % modulus
        assert pow(h, w, modulus) == expected and h == pow(3, exponent, modulus)
        assert [pow(h, w//p, modulus) for p in parts] == sides
    return len(parts)


def inventory(path):
    live = load(path, "<u8", REFERENCE[40][2])
    assert len(live) == 4_093_353 and (live[1:] > live[:-1]).all()
    counts = sizes(live)
    assert counts == [933420, 1044418, 878197, 688626, 345540, 151288, 51864]
    # Check the polynomial identities on the entire inventory, modulo a
    # small public prime and by exact powers of the radix in each batch.
    prime = 167_772_161
    for i in range(0, len(live), 65536):
        z = live[i:i+65536]
        short = z % prime
        square = 2*short**2 % prime
        fourth = (4*((short**2 % prime)**2)) % prime
        assert (square**2 % prime == fourth).all()
        assert (fourth**2 % prime == (square**2 % prime)**2 % prime).all()
        assert not (z % 3 == 0).any()
        for entry in z.tolist():
            middle = 4*entry**4
            assert (2*entry**2)**2 == middle and middle**2 == 16*entry**8
    fixtures = [PUBLIC, BALANCED]
    for a in range(7):
        z = int(live[np.argmax((live & ((2 << a)-1)) == 1 << a)])
        assert z & -z == 1 << a
        fixtures.append(z)
    for z in fixtures:
        assert base(z, 22)**4 == base(z, 21)**2 == base(z, 20)
        assert all(((base(z,s) & -base(z,s)).bit_length()-1)*(1 << s)
                   == (2+4*((z & -z).bit_length()-1))*(1 << 21) for s in WIDTHS)
    for z in fixtures[:2]:
        assert all(pow(base(z, s), 1 << s, prime) == prime-1 for s in WIDTHS)
    sides = sum(proof(z, z == BALANCED) for z in fixtures)
    print("Live, fixtures, side exponents per layout, plain extremes", len(live), len(fixtures),
          sides, (2 << 21)-1, (26 << 21)-1)
    return live


def fields(s):
    step = 1 << (s-2)
    top = (1 << 31)-1
    primes = sorted((q for q in progression_primes(step, top) if q >= 810_024_961), reverse=True)
    assert primes == [q for q in range((1 << 31)-step+1, 810_024_960, -step)
                      if fmpz(q).is_prime()]
    narrow = [p for p in primes if p <= SIGNED]
    wide = [p for p in primes if p > SIGNED]
    print("Layout, signed and wide field stock", s, len(narrow), len(wide))
    return narrow, wide


def cutoff():
    """Minimum integer ratio for the 2^20 parity-enabled midpoint comparison."""
    n = 1 << 20
    count, fixed, mean, cap, variance = guard.moments(13, False)
    assert count == n and guard.EVENTS == 4*n*(n+683)

    def safe(ratio):
        threshold = GUARD*ratio-fixed-n*mean-F(1, 10**10)
        lower, upper = guard.positive_tail(count//2, cap, variance, threshold)
        budget = guard.ball(guard.SPAN_RISK)
        if upper/2 < budget:
            return True
        assert lower/2 > budget
        return False

    low, high = 3000, 5000
    assert not safe(low) and safe(high)
    while low+1 < high:
        mid = (low+high)//2
        if safe(mid):
            high = mid
        else:
            low = mid
    return high


def layouts(live):
    first, last = int(live[0]), int(live[-1])
    ratio = cutoff()
    print("Parity midpoint minimum Q/B²", ratio)
    for s, m in zip(WIDTHS, (21, 11, 6), strict=True):
        narrow, wide = fields(s)
        # All-half lift obstruction with even full 32-bit residues.
        low = base(first, s)
        assert (1 << (64*(m-1))) < (1 << s)*(low//2-1)**4
        if s == 21:
            assert prod(narrow[:m]) >= RATIO*base(last, s)**2
        if s == 20:
            for threshold in (7620, ratio):
                counts = Counter()
                covered = 0
                for k in range(m, -1, -1):
                    q = prod(narrow[:k])*prod(wide[:m-k])
                    # B=16z^8. Invert Q >= threshold*256*z^16 by integer roots.
                    cap, _ = mp.iroot(q//(threshold*256), 16)
                    cap = int(cap)
                    assert threshold*base(cap, s)**2 <= q < threshold*base(cap+1, s)**2
                    end = int(live.searchsorted(np.uint64(cap), side="right"))
                    assert end >= covered
                    if end > covered:
                        counts[k] = end-covered
                        print("Ratio, max signed fields, z cap, class", threshold, k, cap, counts[k])
                    covered = end
                    if covered == len(live):
                        break
                assert sum(counts.values()) == len(live)
        if s != 21:
            import gfn_family_four_repack_carry as carry
            carry.study(live, s, narrow[:22 if s == 20 else 6])


def fixed_order_crossing(plan, target, screen, original, slopes, budget):
    """Cover every class by the most expensive member of its original prefix."""
    def charges(factor):
        return [p + (factor-prices.primary.RATIO)*slopes[key] for p, key, _ in original]

    factor = plan.crossing(target, screen)
    while True:
        rates = charges(factor)
        slope = offset = paid = owner = 0
        for i, stop in enumerate(budget.floors):
            if rates[i] > rates[owner]:
                owner = i
            take = min(plan.jobs, stop)-paid
            p, key, _ = original[owner]
            slope += take*slopes[key]
            offset += take*(p-prices.primary.RATIO*slopes[key])
            paid += take
            if paid == plan.jobs:
                break
        assert paid == plan.jobs and slope > 0
        # Each active affine sum is a lower bound on the envelope at any
        # other factor. Its last affordable point is a new upper bound.
        active = replace(plan, steps=slope, correction=offset)
        limit = active.crossing(target, screen)
        if limit == factor:
            return factor, charges
        assert 0 < limit < factor
        factor = limit


def verify_crossing(paths, plan, factor, charges, target, screen, original, budget,
                    samples, hazard, variance):
    """Rebuild the upper price staircase with two distinct inventories."""
    check = prices.check
    with redirect_stdout(None):
        counts, hits = check.audit.census(paths[0], paths[1:])
        exposure = max(check.audit.exposure(h.total())[0] for h in hits)
    for r in (factor, factor+F(1, 10**14)):
        rates = charges(r)
        upper = list(accumulate(rates, max))
        rows = [(fee, key, size) for fee, (_, key, size) in zip(upper, original, strict=True)]
        with redirect_stdout(None):
            capped = prices.order.budget(rows, samples, hazard, variance, False)
        assert capped.floors == budget.floors and capped.loss == budget.loss
        actual = capped.charge(plan.jobs) - prices.order.SORT
        actual += plan.other + plan.retry*r + screen*plan.late
        assert (actual <= target) == (r == factor)
        # Avoid a Decimal tie at a whole-second jump by testing on
        # either side. The rational budget above checks the jump itself.
        side = r-F(1, 10**15)
        independent = {key: fee for fee, key in check.ranked_classes(counts, prices.decimal(side))}
        ordered = []
        peak = Decimal(0)
        for _, key, _ in original:
            peak = max(peak, independent[key])
            ordered.append((peak, key))
        with redirect_stdout(None):
            batches, loss = check.audit.packing(ordered, counts, hits, exposure,
                                                check.audit.variance_rate(), True)
        assert loss == budget.loss
        decimal_price = check.quote(plan.windows, prices.decimal(screen),
                                    prices.decimal(side), check.prefix_price(batches))(plan.jobs)
        assert (decimal_price < prices.decimal(target)) == (r == factor)
        if r == factor:
            excess = [a-b for a,b in zip(upper, rates, strict=True)]
            print("Capped rows, peak markup ms, debit, slack ms",
                  sum(x > 0 for x in excess), float(max(excess)), loss, float(target-actual))


def price(paths):
    with redirect_stdout(None):
        classes, samples, hazard, variance, fees = prices.order.prepare(paths)
        budget, original, slopes = prices.costs(classes, samples, hazard, variance)
        raw = prices.order.plans(Decimal(1), budget.loss, fees)
        plans = prices.choices(raw, budget, original, slopes, fees)
    plan, = (p for p in plans if p.tick == 1350)
    screen = prices.SCREENS["width"]
    assert (plan.jobs, plan.grants, plan.windows) == (1550678, 3089169, 356472542425)
    cost = plan.bill(prices.TRIAL, screen)
    assert round(prices.annual(cost), 6) == Decimal("92497.833398")
    mixed = prices.TRIAL*(plan.steps+plan.retry)
    print("Primary arithmetic, retries, other charges, total years",
          *(prices.annual(x) for x in (plan.steps*prices.TRIAL, plan.retry*prices.TRIAL,
                                       cost-mixed, cost)))
    for target in prices.TARGETS.values():
        factor = plan.crossing(target, screen)
        assert prices.LOW <= factor <= prices.HIGH
        assert plan.bill(factor, screen) <= target < plan.bill(factor+F(1,10**14), screen)
        print("Target, step change % relative to 0.9% case", prices.annual(target),
              prices.percent(factor/prices.TRIAL))
    target = prices.TARGETS["reference"]*F(95, 100)
    factor, charges = fixed_order_crossing(plan, target, screen, original, slopes, budget)
    verify_crossing(paths, plan, factor, charges, target, screen, original, budget,
                    samples, hazard, variance)
    print("5% target, factor, relative step change %", prices.annual(target),
          prices.decimal(factor), prices.percent(factor/prices.TRIAL))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("live", type=Path)
    cli.add_argument("ranks", type=Path, nargs=2)
    args = cli.parse_args()
    with ctx.workprec(224), localcontext() as context:
        context.prec = 65
        layouts(inventory(args.live))
        price([args.live, *args.ranks])
