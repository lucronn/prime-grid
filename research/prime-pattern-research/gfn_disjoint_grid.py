"""Validate the 235-seed rectangular candidate list and matched GFN exploration costs."""

from decimal import Decimal as D, localcontext
from hashlib import sha256
from math import prod

from flint import fmpz
import gmpy2 as mp
import numpy as np

import gfn_symmetric_budget as budget
import gfn_symmetric_carry as carry
import gfn_symmetric_grid as grid
from gfn_bases import YEAR
from gfn_class_screen import first_strikes
from gfn_doubled_screen import AXES
from gfn_position_gate import h
from structure import primes_through, progression_primes


SIZE = 2399
SEEDS = [2, *primes_through(1489)[2:]]
RANKS = (425666959249, 429437598653, 432365870185, 434888199095,
         437565907625, 440799832187, 445286230543, 451066500401)


def axis(low, high):
    """Keep each repeated prime as a separate occurrence in the assembly plan."""
    values, codes = [], []
    for value in range(low, high+1, 2):
        if value % 3 == 0:
            continue
        remaining = value
        row = []
        for i, prime in enumerate(SEEDS[1:], start=1):
            while remaining % prime == 0:
                remaining //= prime
                row.append(i)
            if remaining == 1:
                break
        if remaining == 1 and len(set(row)) >= 2:
            assert prod(SEEDS[i] for i in row) == value
            values.append(value)
            codes.append(row)
    assert len(values) == SIZE and values[0] == low and values[-1] == high
    assert {i for row in codes for i in row} == set(range(1, 236))
    print("Axis, size, products, digest", low, high, len(values),
          sum(len(row)-1 for row in codes), grid.digest(values))
    return values, codes


def candidates(left, right):
    raw = np.multiply.outer(np.asarray(left, dtype="<u8"), np.asarray(right, dtype="<u8")).ravel()
    assert raw.dtype == np.dtype("<u8")
    raw.sort()
    assert grid.LOW <= raw[0] < raw[-1] <= grid.HIGH
    starts = np.flatnonzero(np.r_[True, raw[1:] != raw[:-1]])
    values = raw[starts]
    del raw
    counts = np.diff(np.r_[starts, SIZE**2])
    del starts
    collisions = int(counts @ (counts-1))//2
    assert len(values) == 5_498_522 and collisions == 263_404
    print("Multiplicity histogram and equal-product pairs", np.bincount(counts).tolist(), collisions)
    # D has no prime below 5. Its largest possible perfect-power exponent is 16.
    assert 5**16 <= grid.HIGH < 5**17
    eligible = np.ones(len(values), dtype=bool)
    for exponent in primes_through(16):
        low = int(mp.iroot(grid.LOW-1, exponent)[0])+1
        high = int(mp.iroot(grid.HIGH, exponent)[0])
        powers = np.arange(low, high+1, dtype="<u8")**exponent
        idx = np.minimum(values.searchsorted(powers), len(values)-1)
        removed = idx[values[idx] == powers]
        assert len(removed) == {2: 34, 3: 2}.get(exponent, 0)
        eligible[removed] = False
    assert np.all(counts[~eligible] == 1)
    values = values[eligible]
    print("Primitive values", len(values), grid.digest(values))
    return values


def census(left, right):
    values = candidates(left, right)
    primes = progression_primes(2*grid.L, 1 << 40)
    assert primes[23] < 1 << 32 < primes[24]
    first, hits = first_strikes(values, primes, left, right, disjoint=True)
    digest = sha256(first.tobytes()).hexdigest()
    assert digest == "e2c9583cda934e26732c065bc7c2695ec96e5424e0cc9055b998722478b90b74"
    live32 = int(np.count_nonzero((first == 0) | (first >= 256)))
    live = values[first == 0]
    assert (hits, live32, len(live)) == (2_093_761, 4_707_852, 3_814_565)
    assert grid.digest(live) == "246b2d5fece6b93ff695b38cf9fde414a5c227435d8b93c877f25b8a90a30f40"
    assert tuple(live[np.array(budget.COUNTS)-1]) == RANKS
    print("Hits, 32 and 40 bit counts, first-strike and survivor digests",
          hits, live32, len(live), digest, grid.digest(live))
    return live


def high_checks(left, right):
    x, left_codes = left
    y, right_codes = right
    starts = {row[0] for row in right_codes}
    batches = [range(start, min(start+128, len(SEEDS))) for start in range(0, len(SEEDS), 128)]
    assert [len(b) for b in batches] == [128, 108]
    space = 12*(len(SEEDS)+len(starts)+256)+2048+4*SIZE+1024
    assert space <= 32768 and SIZE < 4095 and max(SEEDS)**4 < (1 << 64)
    products = sum(len(row)-1 for row in left_codes+right_codes)
    base = 18+22*(len(SEEDS)-1)+products+len(starts)+3*(len(SEEDS)-len(batches))+2*len(batches)
    assert base == 16_857 and len(starts) == 80
    print("Workspace, scale entries, assembly costs, constant", space, len(starts), products, base)
    indices = [grid.bounded.prime(b, doubled=True) for b in (73, 76, 77, 78, 79, 82)]
    indices.append(grid.bounded.prime(77, True, doubled=True))
    for k in indices:
        q = 2*grid.L*k+1
        powers = [pow(p, grid.L, q) for p in SEEDS]
        assert fmpz(q).is_prime() and pow(powers[0], k, q) == 1
        forward = [prod(powers[i] for i in row) % q for row in left_codes]
        assert forward == [pow(v, grid.L, q) for v in x]
        for batch in batches:
            data = powers[batch.start:batch.stop]
            inverse = grid.invert(data, k, q)
            assert inverse is not None and all(a*b % q == 1 for a, b in zip(data, inverse, strict=True))
            powers[batch.start:batch.stop] = inverse
        scaled = {i: -powers[0]*powers[i] % q for i in starts}
        reverse = [scaled[row[0]]*prod(powers[i] for i in row[1:]) % q for row in right_codes]
        assert reverse == [-pow(2*v, -grid.L, q) % q for v in y]
        calls = base+h(k)+len(batches)*h(2*k-1)
        assert calls < 18_000
        print("Bits, k, key products", q.bit_length(), k, calls)
    composite = (1 << 80)-(1 << 40)+1
    k = composite >> 24
    assert composite % 97 == 0 and pow(2, k*grid.L, composite) == 1
    assert grid.invert([pow(p, grid.L, composite) for p in SEEDS[:128]], k, composite) is None
    return base


def campaign(base):
    price = budget.screen_price(base, D(1), batches=2, axes=SIZE)
    ratio = D(2*SIZE)/AXES
    scaled = budget.screen_price(base, ratio, batches=2, axes=SIZE)
    slope = (price-scaled)/(1-ratio)
    gaps = [carry.MIXED-budget.order.length(x) for x in RANKS]
    assert all(a > b for a, b in zip(gaps, gaps[1:])) and gaps[-1] >= 0
    print("Full and scaled screen years, overhead slope", *(round(t, 9) for t in (price, scaled, slope)))
    print("Width gaps", gaps)
    fees = carry.prices()
    # These control budgets and phase times are printed by gfn_scalar_sensitivity.py.
    scenarios = (
        (D(1), D("103611.69951402"), D("114829.67354324"), D("116104.74738445")),
        (D(".99"), D("104644.60438536"), D("115966.32391283"), D("117254.30502001")),
    )
    width_margins = []
    for (rate, relative_control, peak_control, adverse_control), prior in zip(scenarios, budget.JOINT, strict=True):
        old, peak, jobs, retries = budget.quote(gaps, price, rate, prior, fees, include_matched=True)
        fixed_job = fees[0]-fees[4]
        primary = fixed_job+carry.MIXED*budget.MIXED+carry.PLAIN*budget.PLAIN+318*budget.BOUNDARY
        cap = budget.cycle(jobs, rate, gaps, primary)[1]
        draw_extra = 683*(D(".023203218")-D(".019006243"))
        fee_only = old+(318*jobs+D("1.05")*retries)*draw_extra/YEAR
        # Round both per-step times up at 9 decimals in milliseconds.
        mixed, plain = D(".005494249569"), D(".005810674851")
        updated = fixed_job+carry.MIXED*mixed+carry.PLAIN*plain+318*(budget.BOUNDARY+draw_extra)
        # Each missing job saves a whole job. Each shortened job saves mixed steps.
        discount = budget.transferred_discount(jobs, primary, cap, updated, mixed)
        relative = fee_only+(jobs*(updated-318*draw_extra)-discount-cap)/YEAR
        print("Updated fee only", round(fee_only, 8))
        mixed_steps = jobs*carry.MIXED+D("1.05")*retries*carry.SPAN
        adverse = peak+mixed_steps*D(".000090689225")/YEAR
        print("Required share of key-count saving at adverse rates", round((adverse-adverse_control)/(price-scaled), 9))
        peak_max = fixed_job+carry.MIXED*D(".0062248931")+carry.PLAIN*D(".0061468673")
        peak_max += 318*(budget.BOUNDARY+draw_extra)
        peak_discount = budget.transferred_discount(jobs, primary, cap, peak_max, D(".0062248931"))
        width_margins.append(peak_control-peak+peak_discount/YEAR)
        for name, control, years in (("normalized", relative_control, relative), ("peak", peak_control, peak),
                                     ("worst ratio", adverse_control, adverse)):
            saved = control-years
            margin = saved*YEAR*10**6/(mixed_steps+jobs*carry.PLAIN)
            print(name, "fixed, scaled, savings, %, speedup, break-even overhead and extra us per step",
                  *(round(x, 8) for x in (years, years-price+scaled, saved, 100*saved/control,
                                          control/years, 1+saved/slope, margin)))
    print("Peak margins before old width discount", *(round(x, 8) for x in width_margins))
    return width_margins


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable census and pricing checks")
    with localcontext() as ctx:
        ctx.prec = 60
        left = axis(632161, 659273)
        right = axis(659293, 686495)
        assert left[0][-1] < right[0][0]
        base = high_checks(left, right)
        live = census(left[0], right[0])
        budget.covariance()
        budget.sign_checks(live, fresh=True, position_seed=20261222481)
        campaign(base)
