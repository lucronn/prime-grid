"""Screen only a quota-sized subset of terminal left seeds in the clipped GFN strip."""

from collections import Counter
from contextlib import redirect_stdout
from ctypes import POINTER, c_uint32, c_uint64
from decimal import Decimal as D, ROUND_CEILING, localcontext
from functools import cache
from hashlib import sha256
from math import isqrt
from random import Random
from tempfile import TemporaryDirectory

from flint import fmpz
import numpy as np

import gfn_bounded_join as bounded
import gfn_clipped as grid
import gfn_clipped_pool as pool
import gfn_clipped_recovery as recovery
import gfn_discovery as discovery
import gfn_rectangle as rectangle
from gfn_bases import DEBIT, FLOOR, L, YEAR
from gfn_joint_quota import BAND, Terms
from structure import primes_through, progression_primes


PASSED = (5287, 5103, 5141, 5082, 5014, 4951)
SLOTS = 39
SEED = 20261221468


def exclusive(left, right):
    factors = {}
    counts = Counter()
    primes = primes_through(isqrt(max(left+right)))
    for axis in left+right:
        value = axis
        parts = set()
        for p in primes:
            if p*p > value:
                break
            if value % p == 0:
                parts.add(p)
                while value % p == 0:
                    value //= p
        if value > 1:
            parts.add(value)
        factors[axis] = parts
        counts.update(parts)
    unique = {}
    for x in left:
        for p in factors[x]:
            if counts[p] == 1:
                assert x % p == 0 and x % (p*p) != 0
                unique[x] = p
    assert len(unique) == 1479 and min(unique.values()) == 2999
    return unique


def members(x, ys, live):
    ds = x*ys
    ds = ds[(ds >= live[0]) & (ds <= live[-1])]
    indices = live.searchsorted(ds)
    return indices[live[indices] == ds]


def grades(left, right, program, live):
    unique = exclusive(left, right)
    ys = np.array(right, dtype=np.uint32)
    costs = []
    for i, x in enumerate(left):
        seed = program[0][bounded.INTERNAL+i] >> 16 == 65535
        assert seed == (x in unique)
        if seed:
            costs.append((len(members(x, ys, live)), x))
    costs.sort()
    digest = sha256(np.array(costs, dtype="<u4").tobytes()).hexdigest()
    assert digest == "5dd957d1e127a26eed8f707600903163ff7c778d38575ee254442319c1741b67"
    print("Exclusive rows, losses, extrema, digest", len(costs), sum(t[0] for t in costs),
          costs[0], costs[-1], digest)
    return costs


def credit():
    weighted = sum(D(1 << (b-24))*passed/pool.SAMPLES[b][0]
                   for b, passed in enumerate(PASSED, 73))
    return 4*D(str(BAND))*grid.AXES*D(".80")*21*weighted/((1 << 38)*bounded.BASE*YEAR)


@cache
def required(jobs, law):
    probability = D("1.781072417990198")*D(str(law.rate))*78/rectangle.HEIGHT
    needed = FLOOR+law.debits*DEBIT+pool.LOOKUP_RISK
    x = jobs*(1-needed/(1-(1-probability)**jobs))
    if 4*x <= law.spread:
        return grid.LIVE+1
    mean = max(D(jobs), x*(jobs-x)/(x-D(law.spread)/4))
    return int((mean*78/(32*D(str(law.supply)))).to_integral_value(rounding=ROUND_CEILING))


def geometry():
    # For t diagonal steps, (3t-1)^2 <= (sqrt(HIGH)-sqrt(LOW))^2.
    def fits(t):
        a = grid.HIGH+grid.LOW-(3*t-1)**2
        return a > 0 and a*a >= 4*grid.HIGH*grid.LOW

    height = next(t for t in range(1, 4000) if not fits(t))
    jobs = pool.terms(78, Terms())[0]
    seconds = pool.screening(78)/YEAR

    def upper(n):
        count = required(n, Terms())
        axes = height+(count+height-1)//height
        result = seconds*(grid.AXES-axes)/grid.AXES-D(".064")*(n-jobs)
        return result, n, count, axes

    # At least n/alpha inputs are needed even with zero variance.
    min_count = (jobs*780+287)//288
    min_axes = height+(min_count+height-1)//height
    ceiling = seconds*(grid.AXES-min_axes)/grid.AXES
    stop = jobs+int(ceiling/D(".064"))+1
    best = max(upper(n) for n in range(jobs, stop))
    print("Diagonal capacity, no charge bound, same quota, relaxed best", height,
          float(ceiling), upper(jobs), best)


def job_prices(prices):
    with redirect_stdout(None):
        initial, _, _, repeat = discovery.checks(126)
        rates = recovery.lengths.budget.two_term_rates()
    direct = pool.Checks("Direct", pool.upward(initial), pool.upward(repeat))
    cost, retry = prices.split(direct)
    conservative = (prices.fast-4625)/D("1.10")
    per_job = cost-conservative+rates[0]*recovery.MIXED+rates[1]*recovery.PLAIN
    assert per_job/YEAR >= D(".064")
    return per_job, retry, rates[0]


def budget(prices, law):
    jobs = pool.terms(78, law)[0]
    per_job, retry, mixed_price = job_prices(prices)
    shorter = mixed_price*(jobs*recovery.MIXED-recovery.QUOTAS[jobs])
    fixed = prices.fixed+pool.screening(78)-shorter
    generic = (prices.fixed-3600-100*YEAR-41*3_045_904)/82
    old_slots = 38 if law == Terms() else 39

    def years(n, slots):
        cap = pool.retry_limit(n, reserved=7*slots)
        return (fixed+n*per_job+cap*retry+2*slots*generic)/YEAR

    return jobs, years(jobs, old_slots), years


def menu(prices, law, costs, per_row):
    base, original, years = budget(prices, law)
    live, jobs = grid.LIVE, base
    rows = {0:(D(0), jobs, live)}
    assert original.quantize(D(".01")) in (D("112910.47"), D("114042.36"))
    # Even charging no extra retries, larger quotas cannot break even past this limit.
    limit = base+int(len(costs)*per_row/D(".064"))
    for cut, (degree, _) in enumerate(costs, 1):
        live -= degree
        while jobs <= limit and required(jobs, law) > live:
            jobs += 1
        if jobs > limit:
            break
        saving = original-years(jobs, SLOTS)+cut*per_row
        rows[cut] = saving, jobs, live
    top = max(rows, key=lambda i: rows[i][0])
    assert 0 < top < len(rows)-1
    cap = pool.retry_limit(jobs, reserved=7*SLOTS)
    for mean, faults in ((pool.ONE, 1), (pool.TWO, 2)):
        first, quarantine, _, upper = recovery.pressure(jobs, cap, SLOTS, mean, faults)
        assert first+quarantine+upper < pool.RISK
    print("Original, last cut, best cut, saving, jobs and live", float(original), len(rows)-1,
          top, rows[top])
    return rows, original


def choose(prices, costs):
    geometry()
    per_row = credit()
    print("T4-years per row", per_row)
    cases = [menu(prices, law, costs, per_row) for law in (Terms(), pool.STRESS)]
    common = set(cases[0][0]).intersection(cases[1][0])
    cut = max(sorted(common), key=lambda i: min(rows[i][0] for rows, _ in cases))
    print("Robust cut, last removed, first retained", cut, costs[cut-1], costs[cut])
    populations = set()
    for law, (rows, original) in zip((Terms(), pool.STRESS), cases, strict=True):
        saving, jobs, live = rows[cut]
        populations.add(live)
        n, previous, score = rectangle.quota(78, law, live, extra_debit=pool.LOOKUP_RISK)
        assert n == jobs
        half = saving-cut*per_row/2
        print("Chosen plan, live, n, prior, score, retries, saved, half, total, saved %, speedup",
              live, n, round(previous, 13), round(score, 13), pool.retry_limit(n, reserved=7*SLOTS),
              *(round(x, 8) for x in (saving, half, original-saving, 100*saving/original,
                                       original/(original-saving))))
        assert saving >= 50 and half > 0
    assert len(populations) == 1
    return {x for degree, x in costs[:cut]}, populations.pop()


def verify_keys(left, right, program, removed, *, doubled=False):
    keep = [i for i, x in enumerate(left) if x not in removed]
    omit = [i for i, x in enumerate(left) if x in removed]
    order = keep+omit+list(range(len(left), grid.AXES))
    raw, inputs, _, _ = program
    internal = len(raw)-len(inputs)
    length, shift = (2*L, 8) if doubled else (L, grid.SHIFT)
    code = [*raw[:internal], *(raw[internal+i] for i in order)]
    words = (c_uint32*len(code))(*code)
    axes = (c_uint32*grid.AXES)(*(inputs[i] for i in order))
    params = (c_uint32*12)(*range(1, 13))
    with TemporaryDirectory() as folder:
        lib = bounded.build(folder, doubled=doubled)
        lib.trimmed_join.argtypes = [*lib.bounded.argtypes, POINTER(c_uint32), c_uint32]
        lib.trimmed_join.restype = c_uint32
        if doubled:
            positions = [bounded.prime(b, doubled=True) for b in (73, 76, 77, 78, 79, 82)]
            positions.append(bounded.prime(77, True, doubled=True))
        else:
            positions = [bounded.prime(b) for b in range(73, 79)]
        for k in positions:
            q = 1+2*length*k
            keys = (c_uint64*(2*grid.AXES))()
            hits = (c_uint32*64)()
            original, reduced = (c_uint64*6)(), (c_uint64*6)()
            assert lib.trimmed_join(k, words, axes, keys, original, hits, params, len(left)) == 0
            keys = (c_uint64*(2*grid.AXES))()
            assert lib.trimmed_join(k, words, axes, keys, reduced, hits, params, len(keep)) == 0
            # Subtract tag-dependent confirmation products before comparing.
            difference = original[1]-reduced[1]-(23+doubled)*(original[4]-reduced[4])
            assert difference == (22 if doubled else 21)*len(omit)
            assert original[0] == reduced[0] and original[2] == reduced[2]
            xs = [pow(left[i], length, q)*bounded.RADIX % q for i in keep]
            ys = [-pow(y << shift, -length, q)*bounded.RADIX % q for y in right]
            actual = [keys[2*i]+(keys[2*i+1] << 64) for i in range(grid.AXES)]
            assert actual == xs+[0]*len(omit)+ys
            truth = bounded.join(xs, ys)
            expected = [i*len(right)+j for i, j in truth]
            assert sorted(hits[:reduced[5]]) == sorted(expected)
            print("Host bits, retained keys, calls saved, hits", q.bit_length(), len(xs)+len(ys),
                  difference, reduced[5])
        assert lib.trimmed_join(k, words, axes, keys, reduced, hits, params, len(left)+1) == 4
        composite = positions[-1]+1 if doubled else 1 << 53
        assert lib.trimmed_join(composite, words, axes, keys, reduced, hits, params, len(keep)) == 3


def pilot_frame(live, removed, population, right):
    mask = np.ones(len(live), dtype=bool)
    ys = np.array(right, dtype=np.uint32)
    for x in removed:
        mask[members(x, ys, live)] = False
    assert np.count_nonzero(mask) == population
    mask[Random(20261221457).sample(range(len(live)), 4096)] = False
    panel = live[mask]
    indices = Random(SEED).sample(range(len(panel)), 4096)
    print("Fresh population, digest", len(panel), sha256(panel.tobytes()).hexdigest())
    return panel, indices


def pilot(live, removed, population, right, primes):
    panel, indices = pilot_frame(live, removed, population, right)
    rectangle.pilot(panel[indices].astype(np.uint64), primes, grid.SHIFT)


def run():
    left, right = grid.axes()
    with redirect_stdout(None):
        program = bounded.schedule(left, right)
        prices = pool.receipts()
    primes = progression_primes(2*L, 1 << 40)
    assert len(primes) == 9748 and all(fmpz(q).is_prime() for q in primes)
    with redirect_stdout(None):
        live = grid.survivors(primes[:44])
    assert sha256(live.tobytes()).hexdigest() == recovery.DIGEST
    costs = grades(left, right, program, live)
    removed, population = choose(prices, costs)
    verify_keys(left, right, program, removed)
    pilot(live, removed, population, right, primes[44:])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    with localcontext() as context:
        context.prec = 55
        run()
