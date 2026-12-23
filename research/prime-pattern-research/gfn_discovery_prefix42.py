"""Bound supply separately for each cost-ordered prefix of the 42-bit census."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from hashlib import sha256
from math import log
from random import Random
from time import perf_counter

from flint import ctx, fmpz
from gmpy2 import is_prime, jacobi
import numpy as np

from gfn_discovery_field_forecast import SCREEN42, advance, digest
from gfn_discovery_parity_grid import SIZE, clusters
from gfn_discovery_parity_inventory import STEP
from gfn_discovery_parity_tariff import EARLY, MAX_WINDOWS, Plan, YEAR
from gfn_discovery_signed_middle_price import CASES, FEES, STEPS, WINDOWS, blocks


SIZE42 = 3_603_715
DRAWS = 1 << 20
SEED = 20261222421


def limits(jobs):
    """Use fixed rank cutoffs, determined before sampling the deeper bands."""
    end = [*range(blocks.BLOCK, jobs, blocks.BLOCK), jobs]
    needed = [(25*(n+blocks.MARGIN)+11)//12 for n in end]
    assert needed[-1] <= SIZE42
    return [(stop-start, rank) for start, stop, rank in zip([0]+end[:-1], end, needed, strict=True)]


def quotas():
    schedules = {}
    for density, (n, grants, _, _, _) in CASES.items():
        target, original = blocks.delivery(n, density, WINDOWS)
        assert grants == original
        for windows in (WINDOWS, MAX_WINDOWS):
            jobs = round(n*blocks.depth.depth(WINDOWS)/blocks.depth.depth(windows))
            while blocks.delivery(jobs, density, windows)[0] < target:
                jobs += 1
            while blocks.delivery(jobs-1, density, windows)[0] >= target:
                jobs -= 1
            score, starts = blocks.delivery(jobs, density, windows)
            assert blocks.delivery(jobs-1, density, windows)[0] < target <= score
            assert blocks.delivery(jobs+1, density, windows)[0] > score
            schedules[density, windows] = jobs, starts, score
    return schedules


def order_savings(height_prices, sorted_prices):
    """Cap the gain from reordering any common survivor set at equal fill.

    If survivor m ends at height rank i, add the i-m skipped jobs to the
    cheapest m survivors. This is an i-set, so its cost is at least the
    cheapest i-set's cost. The skipped jobs cancel in the difference.
    """
    assert len(height_prices) == len(sorted_prices) == SIZE42
    # A single difference fits in int64. Accumulate in Python integers.
    gap = peak = rank = 0
    for i, change in enumerate(height_prices-sorted_prices, 1):
        gap += int(change)
        assert gap >= 0
        if gap > peak:
            peak, rank = gap, i
    assert gap == 0
    jobs = CASES[D(1)][0]
    for end in (jobs, rank):
        difference = blocks.sum_keys(height_prices[:end])-blocks.sum_keys(sorted_prices[:end])
        assert 0 <= difference <= peak
        if end == rank:
            assert difference == peak
        years = D(difference)/blocks.KEY_SCALE/blocks.rates.YEAR_MS
        print("Height vs price, prefix, key difference, T4-years", end, difference, round(years, 12))


def inventory():
    with redirect_stdout(None):
        columns, rows, previous = blocks.active()
        live, _ = advance(columns, rows, previous, 41)
    assert live.sum() == SIZE42 and digest(live) == SCREEN42
    packed = np.packbits(live, axis=1, bitorder="little")
    stats = clusters(columns, rows, [int.from_bytes(row, "little") for row in packed])
    assert stats == (815_023, SIZE42, 25_642_389, 3_330_926_325)
    fourth = blocks.depth.fourth(stats[2], stats[3], 1 << 20)
    assert fourth < blocks.MOMENT
    print("Fourth moment, new and used", float(fourth), float(blocks.MOMENT))
    # Filter the already verified row-major phase costs before stable sorting.
    keep = live[previous]
    original = blocks.phase_keys(columns, rows, previous)
    height_order = blocks.heights(columns, rows, previous)[1]
    by_height = original[height_order[keep[height_order]]]
    del height_order
    keys = original[keep]
    del original
    order = keys.argsort(kind="stable").astype(np.int32)
    cells = np.flatnonzero(live).astype(np.int32)[order]
    ordered_hash = sha256(cells.astype("<i4", copy=False)).hexdigest()
    assert ordered_hash == "549197ac2cb4168e067531d3a58cd11f990bc6b5581ecf2963b9418248ca378b"
    print("Price-ordered row-major cells SHA256", ordered_hash)
    by_price = keys[order]
    del keys, order
    order_savings(by_height, by_price)
    return columns, rows, cells, by_price


def upper_count(hits):
    limit = hits+1
    while limit-hits-hits*log(limit/hits) < 32:
        limit += 1
    for x in (limit-1, limit):
        assert (x-hits-hits*(D(x)/hits).ln() >= 32) == (x == limit)
    return limit


def sample(columns, rows, cells, ranks):
    rng = Random(SEED)
    left = [x for x, _ in columns]
    right = [r.key for r in rows]
    counts = dict.fromkeys(ranks, 0)
    gates = 0
    start = perf_counter()
    for _ in range(DRAWS):
        low = 1 << rng.randrange(20, 61)
        k = rng.randrange(low, 2*low)
        if k >= 5 << 58 or rng.randrange(k) >= low:
            continue
        q = STEP*k+1
        if not is_prime(q):
            continue
        gates += 1
        if gates <= 64:
            assert fmpz(q).is_prime()
        for rank in ranks:
            i, j = divmod(int(cells[rng.randrange(rank)]), SIZE)
            base = right[i]*left[j]
            odd = base//(base & -base)
            hit = jacobi(q, odd) == (-1)**(k & 1)
            if gates <= 64:
                assert hit == (pow(base, (q-1)//2, q) == (q-1 if k & 1 else 1))
            counts[rank] += hit
    risk = 4*(-D(27)).exp()+(-D(25)).exp()+len(ranks)*(-D(32)).exp()
    assert risk < D("1e-10")
    print("Sampler gates, risk and seconds", gates, risk, round(perf_counter()-start, 5))
    fractions = []
    for rank, count in counts.items():
        bound = upper_count(count)
        fraction = (-D(41*bound)/((1 << 20)-1)).exp()
        fractions.append(fraction)
        print("Rank, sign hits, upper, survival floor", rank, count, bound, round(fraction, 9))
    assert min(fractions) >= D(".48")


def costs(density, windows, jobs, grants, score, work, sampling):
    case = blocks.depth.budget(density, jobs, grants, EARLY, FEES)
    extra = D(86400)/YEAR if sampling else D(0)
    standard = blocks.bill(case, work, STEPS, extra=True)
    slow = blocks.bill(case, work, STEPS, extra=True, slowdown=D("1.05"))
    plan = Plan("rank", windows, jobs, grants, score, max(standard)+extra, max(slow)+extra)
    return plan.costs(D(".086546788"), D(".353919623"), True)


def compare(keys, schedules):
    savings = {}
    for density, (n, grants, repeated, distinct, previous) in CASES.items():
        historical = tuple(blocks.power_ms(x, n) for x in (repeated, distinct))
        target = schedules[density, WINDOWS][2]
        old = costs(density, WINDOWS, n, grants, target, historical, False)
        assert round(old[0], 6) == previous
        for windows in (WINDOWS, MAX_WINDOWS):
            jobs, starts, score = schedules[density, windows]
            cutoffs = limits(jobs)
            amounts = blocks.ceilings(keys, cutoffs)
            work = tuple(blocks.amount(total, jobs) for total in amounts)
            current = costs(density, windows, jobs, starts, score, work, True)
            gain = tuple(a-b for a, b in zip(old, current, strict=True))
            savings[density, windows] = gain
            print("Density, windows, jobs, starts, last rank, delivery", density, windows,
                  jobs, starts, cutoffs[-1][1], round(score, 15))
            print("Cost sums, years", *amounts, *(round(y, 6) for y in current))
            print("Years saved, normal, screen stress, arithmetic stress, both",
                  *(round(y, 6) for y in gain), "speedup", round(old[0]/current[0], 9))
    assert all(min(savings[d, WINDOWS]) > 0 for d in CASES)
    deeper = all(savings[d, MAX_WINDOWS][1] > savings[d, WINDOWS][1] for d in CASES)
    print("Preferred window count", MAX_WINDOWS if deeper else WINDOWS)


def main():
    if not __debug__:
        raise RuntimeError("enable supply and price checks")
    with localcontext() as decimal, ctx.workprec(224):
        decimal.prec = 60
        schedules = quotas()
        ranks = sorted({rank for n, _, _ in schedules.values() for _, rank in limits(n)})
        print("Frozen prefix ranks", ranks, flush=True)
        columns, rows, cells, keys = inventory()
        sample(columns, rows, cells, ranks)
        compare(keys, schedules)


if __name__ == "__main__":
    main()
