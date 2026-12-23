"""Bound the paid survivors of two optional GFN screening extensions."""

from argparse import ArgumentParser
from dataclasses import dataclass
from decimal import Decimal as D, localcontext
from hashlib import sha256
from itertools import combinations, product
from math import ceil, comb, gcd, prod
from random import Random
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz
from gmpy2 import is_prime, jacobi

from gfn_discovery_compact42 import SHALLOW, proper_divisor, retain_prefixes
from gfn_discovery_fingerprint_depth import (
    EARLY, EXTENDED, MARGIN, RATE, SCHEDULES, SETUP, WINDOWS, YEAR, blocks, prefix,
)
from gfn_discovery_fingerprint_optimum import MIN_MS, job_floor
from gfn_discovery_parity_grid import N, SIZE, VARIABLE, axis, select
from gfn_discovery_parity_inventory import STEP


WHEEL = (3, 5, 7, 11, 13, 17, 19)
PERIOD = prod(WHEEL)
PROPOSALS = 1 << 19
CELLS = 1 << 17
POPULATION = 5_801_814
MINIMUM = 1_550_000
RANGES = ((SHALLOW, WINDOWS, 202612228401), (WINDOWS, EXTENDED, 202612228402))
SCALE = 10**12


@dataclass(frozen=True)
class Sample:
    positions: int
    thinned: int
    primes: int
    deficit: int
    gate_hash: str
    count_hash: str


SAMPLES = {
    SHALLOW: Sample(284_293_433_722_681_178, 313_720, 32_726, 9_492_238,
                    "27e78325e043dac2d7c213e9362d46c8f986826c34f9dcfc7d07d0a3726216e1",
                    "c1212b3789126a96949df3d03e20320af6c101aafc2fc80ebadf28e98d74f3ad"),
    WINDOWS: Sample(325_416_089_891_070_791, 397_380, 40_576, 10_531_210,
                    "1c4bb86f24c031f9716e0aa7a86a95326cc9a670e70c8bc2b55599a156aa9ae8",
                    "7d834bbfdf8d993b02d22047fd0b6fe963c279f594bad84917cd4ef35a7be940"),
}


def wheel_size(low, high):
    """Count admissible k by inclusion-exclusion and by sieving the partial period."""
    size = 0
    for r in range(len(WHEEL)+1):
        for factors in combinations(WHEEL, r):
            d = prod(factors)
            root = -pow(STEP, -1, d) % d
            count = (high-1-root)//d - (low-1-root)//d
            size += (-1)**r * count
    periods, tail = divmod(high-low, PERIOD)
    eligible = np.ones(tail, dtype=np.bool_)
    for p in WHEEL:
        first = (-pow(STEP, -1, p)-low) % p
        eligible[first::p] = False
    assert size == periods*prod(p-1 for p in WHEEL)+int(eligible.sum())
    return size


def proposals(low, high, seed):
    rng = Random(seed)
    thinned = 0
    certified = []
    for _ in range(PROPOSALS):
        while True:
            k = rng.randrange(low, high)
            q = 1+STEP*k
            if gcd(q, PERIOD) == 1:
                break
        if rng.randrange(k) < low:
            thinned += 1
            if is_prime(q):
                assert fmpz(q).is_prime()
                certified.append(k)
    return thinned, certified


def packed_signs(values, size):
    bits = np.fromiter(values, dtype=np.uint8, count=size)
    return int.from_bytes(np.packbits(bits, bitorder="little"), "little")


def sample(columns, rows, start, end, seed):
    timer = process_time()
    low, high = start*STEP, end*STEP
    positions = wheel_size(low, high)
    thinned, gates = proposals(low, high, seed)
    moduli = [1+STEP*k for k in gates]
    h = len(gates)
    assert 1 < h <= PROPOSALS
    print("Start, wheel, thinned, certified, distinct, CPU seconds",
          start, positions, thinned, h, len(set(gates)), round(process_time()-timer, 3))

    def signs(x):
        return packed_signs((jacobi(x, q) < 0 for q in moduli), h)

    atoms = [signs(x) for x in VARIABLE]
    factors = {d: signs(d) for d in {row.d for row in rows}}
    parity = packed_signs((k & 1 for k in gates), h)
    left = [atoms[a] ^ atoms[b] ^ atoms[c] for _, (a, b, c) in columns]
    right = [atoms[r.pair[0]] ^ atoms[r.pair[1]] ^ factors[r.d] ^ parity for r in rows]
    counts = np.empty((CELLS, 2), dtype="<u4")
    rng = Random(seed+100)
    deficit = 0
    for t in range(CELLS):
        while True:
            cell = rng.randrange(SIZE**2)
            i, j = divmod(cell, SIZE)
            if rows[i].unique >> j & 1:
                break
        mismatch = right[i] ^ left[j]
        hits = h-mismatch.bit_count()
        counts[t] = cell, hits
        deficit += max(0, h-2*hits)
        if t < 32:
            base = rows[i].key*columns[j][0]
            for l in range(t, h, max(32, h//32)):
                q = moduli[l]
                euler = pow(base, (q-1)//2, q)
                assert euler in (1, q-1)
                assert ((mismatch >> l) & 1) == ((euler == q-1) ^ (gates[l] & 1))
    record = Sample(positions, thinned, h, deficit,
                    sha256(np.array(gates, dtype="<u8")).hexdigest(),
                    sha256(counts).hexdigest())
    print("Hits min, max, sum, total CPU seconds", counts[:, 1].min(), counts[:, 1].max(),
          counts[:, 1].sum(), round(process_time()-timer, 3))
    print(record)
    return record


def deviance(x, mean):
    if not x:
        return mean
    return x*(x/mean).ln()-x+mean


def floor_probability(low, sample):
    """Invert both sampling bounds, then verify the conservative sides in Arb."""
    h = D(sample.deficit)/sample.primes
    upper = int(h)+1
    while deviance(h, D(upper)) < 30:
        upper += 1
    assert deviance(h, D(upper-1)) < 30
    scale = D(sample.positions)/low
    z = scale*sample.primes/(2*PROPOSALS)
    y = (1-(-z).exp())*(1-D(POPULATION*upper)/(MINIMUM*CELLS))
    assert 0 < y < 1
    lo, hi = 1, int(y*SCALE)
    while hi-lo > 1:
        mid = (lo+hi)//2
        if PROPOSALS*deviance(y, D(mid)/SCALE) >= 30*scale:
            lo = mid
        else:
            hi = mid
    count = arb(sample.deficit)/sample.primes
    assert count < upper and count*(count/upper).log()-count+upper > 30
    b = arb(sample.positions)/low
    ref = b*sample.primes/(2*PROPOSALS)
    observed = (1-(-ref).exp())*(1-arb(POPULATION*upper)/(MINIMUM*CELLS))
    u = arb(lo)/SCALE
    assert u < observed
    assert PROPOSALS*(observed*(observed/u).log()-observed+u) > 30*b
    assert PROPOSALS*deviance(y, D(hi)/SCALE) < 30*scale
    print("Fractional deficit, upper count, b, z, y, mean floor",
          round(h, 8), upper, round(scale, 12), round(z, 12), round(y, 12), D(lo)/SCALE)
    return D(lo)/SCALE


def measure():
    assert STEP == 1 << 22 and N*2 == STEP and PERIOD == 4_849_845
    columns = axis()
    rows = select(columns)
    assert sum(row.unique.bit_count() for row in rows) == POPULATION
    for start, end, seed in RANGES:
        record = sample(columns, rows, start, end, seed)
        assert record == SAMPLES[start]


def cap_for(n, low, u):
    """Largest guaranteed saving by the fixed singleton-gate Chernoff bound."""
    pair = D(1 << 18)/low
    assert D(3)/(low-1) <= pair
    loss = D(n*(n-1))/(low-1)+60*n*pair
    assert loss < D(".0001")
    mean = n*u-loss
    lo, hi = 1, int(mean)
    while hi-lo > 1:
        mid = (hi+lo)//2
        if deviance(D(mid-1), mean) >= 22:
            lo = mid
        else:
            hi = mid
    assert deviance(D(lo-1), mean) > 22 > deviance(D(lo), mean)
    exact = arb(n)*int(u*SCALE)/SCALE-arb(n*(n-1))/(low-1)-arb(60*n << 18)/low
    assert exact > lo and exact-(lo-1)+(lo-1)*((lo-1)/exact).log() > 22
    assert exact-lo+lo*(lo/exact).log() < 22
    assert MINIMUM <= n-lo and lo < blocks.BLOCK
    return n-lo, mean


@dataclass(frozen=True)
class Schedule:
    jobs: int
    paid: int
    grants: int
    score: D
    risk: D


def compact(n, density, start, end, u, resize):
    low = start*STEP
    paid, _ = cap_for(n, low, u)
    grid = blocks.depth.GRID
    p = grid.PROBABILITY*density*blocks.depth.depth(start)
    assert p < D(low-1)/(end*STEP-1)
    recovery = blocks.RECOVERY
    grants = recovery.capacities(paid if resize else n, recovery.MASS)[0]+5000
    fill = 1-blocks.loss(n)/n
    gross = fill*(1-(1-p)**n)
    score = D(0)
    previous = D(1)
    worst = None
    for gap in recovery.GAPS:
        limit = min(n-gap, paid)
        risk = recovery.pressure(limit, recovery.MASS, (grants, grants), grid.INFLATION)[0]
        if gap == 0:
            worst = risk
        assert 0 <= risk <= previous
        lower = recovery.prefix_floor(n, gap, p, p, fill, gross)
        score += (previous-risk)*lower
        previous = risk
    assert (1-worst)*gross <= score <= gross
    replacement = D(comb(61, 2) << 18)/low + D(1)/(low-1)
    error = replacement + 4*(-D(30)).exp() + (-D(22)).exp()
    return Schedule(n, paid, grants, score-grid.DEBIT-error, worst)


def crossing(start, density, target, evaluate):
    # Reject every earlier quota even with full supply and no avoidable risk.
    first = ceil(job_floor(target, density*blocks.depth.depth(start)))
    previous = evaluate(first-1)
    assert previous.score < target
    for n in range(first, first+64):
        row = evaluate(n)
        if row.score >= target:
            assert previous.score < target <= row.score < evaluate(n+1).score
            print("Intent, paid, grants, risk, adjacent scores", n, row.paid, row.grants,
                  round(row.risk, 14), round(previous.score, 18), round(row.score, 18))
            return row
        previous = row
    raise ArithmeticError("No crossing within quota bracket")


def decisions(start, end, density, target, u):
    print("Starting windows, ending windows, yield", start, end, density)

    def control(n):
        score, grants = blocks.delivery(n, density, start)
        return Schedule(n, n, grants, score, D(0))

    original = crossing(start, density, target, control)
    unchanged = crossing(start, density, target,
                         lambda n: compact(n, density, start, end, u, False))
    resized = crossing(start, density, target,
                       lambda n: compact(n, density, start, end, u, True))
    _, mean = cap_for(resized.jobs, start*STEP, u)
    print("Mean floor, reduction, net vs control",
          round(mean, 8), resized.jobs-resized.paid, original.jobs-resized.paid)
    return original, unchanged, resized


def limits(n, ranks, start, density):
    # Keep the published 100k deadlines through 1.6M, rounding new ranks up.
    result = prefix.limits(min(n//blocks.BLOCK, 16)*blocks.BLOCK)
    filled = sum(count for count, _ in result)
    while filled < n:
        count = min(blocks.BLOCK, n-filled)
        filled += count
        if start == WINDOWS:
            assert filled == n
            last = SCHEDULES[density, WINDOWS][1]
        elif filled <= 1_679_783:
            requested = prefix.limits(filled)[-1][1]
            last = next(j for j in ranks if j >= requested)
        else:
            last = next(j for j in ranks if j > result[-1][1] and
                        489*j >= 1000*(filled+blocks.MARGIN))
        result.append((count, last))
    previous = filled = 0
    for count, rank in result:
        filled += count
        assert rank in ranks and previous < rank <= prefix.SIZE42
        assert rank*489 >= 1000*(filled+blocks.MARGIN)
        previous = rank
    assert filled == n and len(result) == ceil(n/blocks.BLOCK)
    return result


def trimmed(limits, reduction):
    # If the paid slots are unspecified, relax them to the latest deadlines.
    (first, rank), *later = limits
    assert 0 <= reduction < first
    return [(first-reduction, rank), *later]


def work_bounds(keys, ranks, start, density, row):
    deadlines = limits(row.jobs, ranks, start, density)
    reduction = row.jobs-row.paid
    sums = blocks.ceilings(keys, trimmed(deadlines, reduction))
    work = tuple(blocks.amount(total, row.paid) for total in sums)
    full = blocks.ceilings(keys, deadlines)
    if start == WINDOWS and not reduction:
        assert (row.jobs, deadlines[-1][1], *sums) == SCHEDULES[density, start]
    assert all(cost + reduction*MIN_MS <= blocks.amount(total, row.jobs)
               for cost, total in zip(work, full, strict=True))
    print("Blocks, last rank, paid, sums", len(deadlines), deadlines[-1][1], row.paid, *sums)
    return work


def costs(density, start, end, row, work):
    # Reuse primary pricing including the original sorting, sampling and prep days.
    initial = prefix.costs(density, start, row.paid, row.grants, row.score, work, True)
    if start == end:
        return initial
    new = end-start
    fixed = ((new+63)//64)*SETUP + 2*86400
    return tuple(value+(fixed+new*RATE*MARGIN**2*factor)/YEAR
                 for value, factor in zip(initial, (1, MARGIN)*2, strict=True))


def compare(keys, ranks, start, end, density, target, u):
    original, retained, resized = decisions(start, end, density, target, u)
    assert (retained.jobs, retained.paid) == (resized.jobs, resized.paid)
    assert retained.grants > resized.grants
    control_work = work_bounds(keys, ranks, start, density, original)
    paid_work = work_bounds(keys, ranks, start, density, resized)
    base = costs(density, start, start, original, control_work)
    funded = costs(density, start, end, retained, paid_work)
    new = costs(density, start, end, resized, paid_work)
    for label, values in (("Control", base), ("Original grants", funded), ("Resized", new)):
        print(label, *(round(x, 9) for x in values))
    print("Saved years, percent, speedup", round(base[0]-new[0], 9),
          round(100*(1-new[0]/base[0]), 8), round(base[0]/new[0], 10))
    if start == SHALLOW:
        assert all(a < b < c for a, b, c in zip(new, funded, base, strict=True))
        if density == 1:
            assert round(base[0], 6) == D("96465.071740")
            assert resized.paid < 1_598_165
            assert funded[0] < D("96186.809898") and funded[1] < D("96532.689926")
    elif density == 1:
        assert round(base[0], 6) == D("95750.485438")
    for i, factor in enumerate((D(1), MARGIN)):
        unit = MARGIN**2*factor/YEAR
        delta = (end-start)*unit
        total = (end-EARLY)*unit
        tie = RATE+(base[i]-new[i])/delta
        shared = RATE+(base[i]-new[i])/total
        assert abs(new[i]+(tie-RATE)*delta-base[i]) < D("1e-45")
        assert abs(new[i]+(shared-RATE)*total-base[i]) < D("1e-45")
        print("Stress, incremental tie ms, all-window tie ms, half-rate control and proposed",
              factor, round(1000*tie, 9), round(1000*shared, 9),
              round(base[i]-RATE*(total-delta)/2, 9), round(new[i]-RATE*total/2, 9))


def price():
    ranks = sorted({s for n, _, _ in prefix.quotas().values() for _, s in prefix.limits(n)})
    assert len(ranks) == 22
    assert (-D(41*prefix.upper_count(17_207))/(prefix.DRAWS-1)).exp() > D(".489")
    keys = prefix.inventory()[-1]
    target = blocks.delivery(1_591_069, D(1), WINDOWS)[0]
    print("Target, screen and setup seconds", target, RATE, SETUP)
    for start, end, _ in RANGES:
        u = floor_probability(start*STEP, SAMPLES[start])
        for density in prefix.CASES:
            compare(keys, ranks, start, end, density, target, u)


def small_gates(k, available):
    """Two pairs of jobs with a shared coordinate per pair, and independent gates."""
    shifts = list(product(range(k), repeat=2))
    distributions = []
    for a, b in shifts:
        outcomes = []
        for x, y in shifts:
            flags = (x == 0, x == a, y == 0, y == b)
            hits = available & sum(1 << i for i, flag in enumerate(flags) if flag)
            outcomes.append(hits)
        distributions.append(outcomes)
    # One extra law mixes over both translations independently.
    return distributions + [sum(distributions, [])]


def occupancy_controls():
    cases = traps = repeated = 0
    for active in range(16):
        subsets = [mask for mask in range(16) if mask & active == mask]
        for first, second in product(small_gates(2, active), small_gates(3, active)):
            trials = len(first)*len(second)
            singles = []
            true_mass = chord = lost = pairs = 0
            for a, b in product(first, second):
                x, y = a.bit_count(), b.bit_count()
                retained = (a if x == 1 else 0) | (b if y == 1 else 0)
                singles.append(retained)
                true_mass += 1 << (4-(a | b).bit_count())
                chord += 1 << (4-retained.bit_count())
                lost += x*(x > 1)+y*(y > 1)
                pairs += x*(x-1)+y*(y-1)
                repeated += bool(a & b)
            assert lost <= pairs and true_mass <= chord
            misses = [sum(not (s & mask) for s in singles) for mask in range(16)]
            for mask in subsets:
                bits = [1 << j for j in range(4) if mask >> j & 1]
                assert misses[mask]*trials**len(bits) <= trials*prod(misses[j] for j in bits)
            # At t=log 2, compare the entire Laplace transform with the product.
            assert chord*trials**3 <= prod(trials+misses[1 << j] for j in range(4))
            if active == 3:
                raw = [a | b for a, b in product(first, second)]
                separate = sum(not (s & 1) for s in raw)*sum(not (s & 2) for s in raw)
                traps += trials*raw.count(0) > separate
            cases += 1
    assert traps and repeated
    print("Gate laws, failures without discard, repeated strikes", cases, traps, repeated)


def prefix_controls():
    # Charge short lists and compare exact retry tails on every retained prefix.
    recovery = blocks.RECOVERY
    tails = []
    for mean in (recovery.pool.ONE, recovery.pool.TWO):
        p = 1-(-mean*blocks.depth.GRID.INFLATION).exp()
        law = [D(0)]
        for jobs in range(1, 6):
            retries, reserved = 3, 1
            risk = sum(p**sum(flags)*(1-p)**flags.count(0)
                       for flags in product((0, 1), repeat=jobs+retries)
                       if sum(flags) > retries-reserved)
            assert law[-1] <= risk <= recovery.retry_tail(jobs, retries, reserved, p, True)
            law.append(risk)
        tails.append(law)
    cases = 0
    assert proper_divisor(10, 4, 73) and not proper_divisor(10, 4, 71)
    for slots in product(range(4), repeat=5):
        # 0 missing, 1 ordinary, 2 prime, 3 proved composite.
        jobs = np.array([i for i, value in enumerate(slots) if value], dtype=int)
        flags = np.array(slots)[jobs]
        checkpoint = np.arange(6)
        paid, boundaries = retain_prefixes(jobs, flags == 3, checkpoint)
        for cap in range(6):
            if len(paid) > cap:
                continue
            for k, stop in enumerate(boundaries):
                expected = [i for i in jobs[:k] if slots[i] == 2]
                assert expected == [i for i in paid[:stop] if slots[i] == 2]
                assert stop <= min(k, cap)
                assert all(law[stop] <= law[min(k, cap)] for law in tails)
            cases += 1
    print("Packed lists and affordable caps checked under both incident laws", cases)


def price_controls():
    tests = 0
    for a, b, c in combinations(range(2, 9), 3):
        limits = [(2, a), (1, b), (1, c)]
        keys = np.arange(c, dtype=np.int64)+1
        for flags in product((False, True), repeat=c):
            jobs = blocks.select(np.arange(c), np.array(flags), limits)
            for count in range(len(jobs)+1):
                # A cap of three out of four can trim one slot from the first block.
                cap = 3 if count <= 3 else 4
                upper = blocks.ceilings(keys, trimmed(limits, 4-cap))[1]
                for paid in combinations(jobs, count):
                    assert sum(keys[i] for i in paid) <= upper
                    tests += 1
    print("Distinct paid subsequences below trimmed price ceiling", tests)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--sample", action="store_true", help="Regenerate both sign samples")
    parser.add_argument("--controls-only", action="store_true", help="Run the finite checks only")
    args = parser.parse_args()
    occupancy_controls()
    prefix_controls()
    price_controls()
    if not args.controls_only:
        if args.sample:
            measure()
        price()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all sampling and price checks")
    with localcontext() as decimal, ctx.workprec(224):
        decimal.prec = 60
        main()
