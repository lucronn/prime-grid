"""Reserve blocks of short GFN powers using the fixed 41-bit inventory."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from functools import cache
from hashlib import sha256
from itertools import combinations_with_replacement, product
from time import monotonic

import numpy as np
from flint import arb, ctx

from gfn_discovery_parity_extremes import active
from gfn_discovery_parity_grid import N
from gfn_discovery_skipped_price import RATES, depth, inputs, parity, rates, reprice


POPULATION = 3_692_511
HEIGHT = 333_192_839
BLOCK = 100_000
MARGIN = 50_000
PRIMARY_JOBS = 1_618_065
ORIGIN = 332_000_000
KEY_SCALE = 10**12
WINDOWS = (depth.FULL+1)//2
PRIMARY_WINDOWS = (17*WINDOWS+15)//16
MOMENT = depth.fourth(26_824_607, 3_630_021_647, 1 << 19)
RECOVERY = depth.GRID.RECOVERY
# Round the verified three-receipt rates upward in the final decimal place.
K_RATES = (D("5.386190571241010"), D("5.350468649519841"))
PEAKS = (D("8.930090"), D("11.726976"), D("27.140806"))
SETUP_MS = D("160.119797")
REFERENCE = {D(1): D("97720.966577"), D(".99"): D("98689.637240"),
             D(".95"): D("102814.138635")}
DIGEST = "2423cee1d27b49a05c5639989e8523b3d8899dcd2592eef9335c761fc76157ac"


def heights(columns, rows, live):
    """Exact row-major bit lengths of C^N+1. Even C cannot cross a bit boundary."""
    started = monotonic()
    bits = np.empty(POPULATION, dtype="<i4")
    scale = 1 << 32
    log2 = arb(2).log()

    def fixed(x):
        return int((N*scale*arb(x).log()/log2).floor().unique_fmpz())

    right = np.array([fixed(x) for x, _ in columns], dtype=np.int64)
    offset = 0
    for row, mask in zip(rows, live, strict=True):
        left = fixed(row.key)
        assert 0 < left < (1 << 63)-int(right.max())
        total = left+right[mask]
        # Each floor discards <1 unit, so the sum cannot carry across 2^32.
        assert np.all((total & (scale-1)) < scale-1)
        bits[offset:offset+len(total)] = (total >> 32)+1
        offset += len(total)
    assert offset == POPULATION and sha256(bits.tobytes()).hexdigest() == DIGEST
    order = bits.argsort(kind="stable")
    ordered = bits[order]
    assert ordered[0] == 332_192_807 and ordered[-1] == 332_825_253
    assert int(ordered.sum()) == 1_227_248_291_803_889
    print("Sorted height range, sum, sorting and log seconds",
          ordered[0], ordered[-1], ordered.sum(), round(monotonic()-started, 5))
    return ordered, order


def phase_keys(columns, rows, live):
    """Keep all twelve decimal places per millisecond in a signed 64-bit key."""
    started = monotonic()
    masks = [int.from_bytes(row, "little") for row in np.packbits(live, axis=1, bitorder="little")]
    with redirect_stdout(None):
        phases = parity.phase_lengths(columns, rows, masks)
    mixed, plain = (int(r*KEY_SCALE) for r in RATES)
    assert tuple(D(k)/KEY_SCALE for k in (mixed, plain)) == RATES
    keys = np.empty(POPULATION, dtype=np.int64)
    offset = 0
    for suffix, lengths, _ in rates.phase_rows(columns, rows, masks, phases):
        base = lengths+suffix-ORIGIN
        shift = suffix*(plain-mixed)
        assert -2**63 < shift < 0 < int(base.min())*mixed+shift
        assert int(base.max())*mixed < 2**63
        keys[offset:offset+len(lengths)] = base*mixed+shift
        offset += len(lengths)
    assert offset == POPULATION
    digest = sha256(keys.astype("<i8", copy=False).tobytes()).hexdigest()
    assert digest == "b1fdebe6830cc4d40287289bb4a259e816b08383660bc1830cca5f44944a9eae"
    print("Phase key SHA-256 and seconds", digest, round(monotonic()-started, 5))
    return keys


def sum_keys(values):
    """The full sum needs more than 64 bits. Each limb sum fits in 54 bits."""
    values = values.astype(np.int64, copy=False)
    high = int((values >> 32).sum())
    low = int((values & 0xffffffff).sum())
    return (high << 32)+low


def amount(total, n):
    return RATES[0]*ORIGIN*n+D(total)/KEY_SCALE


def shallow_dispatch(keys, height_order, n):
    """Compare three matched subsets before supplying any later outcomes."""
    started = monotonic()
    order = keys.argsort(kind="stable")
    flags = np.ones(POPULATION, dtype=bool)
    cheapest = select(order, flags, blocks(n))
    short = select(height_order, flags, blocks(n))
    assert len(short) == len(cheapest) == n
    chosen = np.zeros(POPULATION, dtype=bool)
    chosen[cheapest] = True
    sums = [amount(sum_keys(group), n) for group in (keys[:n], keys[short], keys[cheapest])]
    assert sums[0] >= sums[1] >= sums[2]
    print("41-bit dispatch ms before common credit, row-major, height, price", *sums)
    print("Replaced vs row-major and height, sort and dispatch seconds",
          n-int(chosen[:n].sum()), n-int(chosen[short].sum()), round(monotonic()-started, 5))
    return keys[order]


def cumulative_hazard():
    """Apply the existing one-sided sampler bound to all the shorter screens."""
    return D(POPULATION*524288*42*18223)/(524287*1048576)


@cache
def deadline(t):
    hazard = cumulative_hazard()

    def mean(j):
        return j*(-hazard/j).exp()

    low, high = t, POPULATION
    while high-low > 1:
        mid = (low+high)//2
        if mean(mid) >= t+MARGIN:
            high = mid
        else:
            low = mid
    assert mean(low)+D("1e-16") < t+MARGIN < mean(high)-D("1e-16")
    return high


def blocks(n):
    ends = [*range(BLOCK, n, BLOCK), n]
    return [(stop-start, deadline(stop)) for start, stop in zip([0]+ends[:-1], ends, strict=True)]


def select(order, survives, limits):
    """Return 41-bit row-major IDs. Each flag belongs to that unique candidate."""
    if survives.shape != order.shape or survives.dtype != np.bool_:
        raise ValueError("Expected one deep survival flag per candidate")
    eligible = np.flatnonzero(survives[order])
    used = 0
    for capacity, stop in limits:
        available = int(eligible.searchsorted(stop))
        used = min(used+capacity, available)
    return order[eligible[:used]]


def ceilings(values, limits):
    """Upper sums with repeated block peaks and with distinct rank constraints."""
    repeated = distinct = 0
    end = len(values)
    for capacity, stop in reversed(limits):
        repeated += int(values[stop-1])*capacity
        end = min(end, stop)
        start = end-capacity
        assert start >= 0
        distinct += sum_keys(values[start:end])
        end = start
    assert distinct <= repeated
    return repeated, distinct


def controls():
    cases = traps = 0
    for size in range(2, 8):
        values = np.arange(size)//2+4
        order = np.arange(size)[::-1]
        for stops in combinations_with_replacement(range(1, size+1), 3):
            if any(j > stop for j, stop in enumerate(stops, 1)):
                continue
            limits = [(1, stop) for stop in stops]
            upper, distinct = ceilings(values, limits)
            peak = 0
            for flags in product((False, True), repeat=size):
                selected = select(order, np.array(flags), limits)
                counts = [sum(flags[size-stop:]) for stop in stops]
                missing = max([0]+[i-count for i, count in enumerate(counts, 1)])
                assert len(selected) == 3-missing
                assert selected.tolist() == [i for i in order if flags[i]][:3-missing]
                traps += missing > max(0, 3-counts[-1])
                peak = max(peak, int(values[size-1-selected].sum()))
                cases += 1
            assert peak == distinct <= upper
    assert traps
    print("Small screens and final-count counterexamples", cases, traps)


def loss(n):
    bound = 27*MOMENT/(256*MARGIN**3)
    return ((n+BLOCK-1)//BLOCK)*D(bound.numerator)/bound.denominator


def delivery(n, density, windows, *, inverse=False):
    assert (windows << 22) < (5 << 58)
    p = depth.GRID.PROBABILITY*density*depth.depth(windows)
    fill = 1-loss(n)/n
    # The optional sensitivity uses the maximum physical height of the whole
    # observed panel. Constant H controls the primary schedule.
    if inverse:
        p *= D(HEIGHT)/332_825_253
    grants = RECOVERY.capacities(n, RECOVERY.MASS)[0]+5000
    gross = fill*(1-(1-p)**n)
    score, _ = RECOVERY.delivery(n, p, fill, gross, RECOVERY.MASS,
                                 (grants, grants), depth.GRID.INFLATION)
    return score-depth.GRID.DEBIT-D(3)/((windows << 22)-1), grants


def crossing(original, windows, *, inverse=False):
    density = original.density
    p = depth.GRID.PROBABILITY*density*depth.depth(WINDOWS)
    target, old_grants, _ = depth.delivery(original.jobs, p, MOMENT, 1_740_000, WINDOWS)
    assert old_grants == original.starts
    center = round(original.jobs*depth.depth(WINDOWS)/depth.depth(windows))
    if inverse:
        center = round(D(center)*332_825_253/HEIGHT)
    for n in range(center-8, center+17):
        score, grants = delivery(n, density, windows, inverse=inverse)
        if score >= target:
            prior, _ = delivery(n-1, density, windows, inverse=inverse)
            assert prior < target <= score
            return n, grants, prior, target, score
    raise AssertionError("No crossing within local bracket")


def power_ms(total_bits, jobs):
    # Every job has at least N-1 plain steps. Using B steps overall is an
    # overestimate because the exponent also removes terminal witness factors.
    mixed, plain = RATES
    assert mixed > plain
    return mixed*total_bits+(plain-mixed)*(N-1)*jobs


def bill(case, work, steps, *, extra=False, slowdown=D(1)):
    pilot_fee, integration_fee = rates.fees(case)[1:]
    discount = sum(count*(s-k) for count, s, k in zip(steps, RATES, K_RATES, strict=True))
    setup = SETUP_MS*(case.jobs+case.starts*parity.PREMIUM)/rates.YEAR_MS
    selection = D(86400)/depth.YEAR if extra else D(0)
    costs = []
    for total, fee in zip(work, (pilot_fee, integration_fee), strict=True):
        arithmetic = case.arithmetic(total-case.jobs*discount, *RATES)
        costs.append(fee+setup+selection+slowdown*arithmetic)
    return reprice(case, *costs, PEAKS)


def stress(case, work, steps, windows, *, extra=False):
    normal = max(bill(case, work, steps, extra=extra))
    slow = max(bill(case, work, steps, extra=extra, slowdown=D("1.05")))
    screen = depth.setup_stress(windows)
    return normal, normal+screen, slow, slow+screen


def original_work(case, phases, hist):
    unit, _ = rates.largest(phases, *RATES)
    return case.jobs*unit, rates.expensive(hist, case.jobs, *RATES)


def compare_exact(keys, case, steps, windows, ref, height_price):
    n = case.jobs
    work = tuple(amount(total, n) for total in ceilings(keys, blocks(n)))
    pilot, full = bill(case, work, steps, extra=True)
    price = max(pilot, full)
    smallest = amount(sum_keys(keys[:n]), n)
    largest = amount(sum_keys(keys[-n:]), n)
    assert smallest <= work[1] <= largest
    if windows == PRIMARY_WINDOWS:
        independent = {1_618_065: D("2931923380638802.559944494669"),
                       1_634_410: D("2961559053912092.217124859574"),
                       1_704_007: D("3087764629800988.507448589651")}
        assert work[1] == independent[n]
    low = bill(case, (smallest, smallest), steps, extra=True)[1]
    high = bill(case, (largest, largest), steps, extra=True)[1]
    stress_prices = stress(case, work, steps, windows, extra=True)
    print("Phase arithmetic ms, repeated, distinct, smallest, largest", *work, smallest, largest)
    print("Phase pilot and integration, optimistic and adverse distinct",
          *(round(x, 6) for x in (pilot, full, low, high)))
    print("Phase years saved vs prior, high screen, slow powers, both",
          *(round(a-b, 6) for a, b in zip(ref, stress_prices, strict=True)))
    print("Gain vs height, adverse, remaining to optimistic, five-year gate",
          round(height_price-price, 6), round(high-price, 6), round(price-low, 6),
          height_price-price >= 5)


def compare(original, sorted_bits, keys, fees, steps, phases, hist):
    density = original.density
    ref = stress(original, original_work(original, phases, hist), steps, WINDOWS)
    assert round(ref[0], 6) == REFERENCE[density]
    print("Density, prior nominal, screen, arithmetic, both", density, *(round(v, 6) for v in ref))
    unrestricted = amount(sum_keys(keys[-original.jobs:]), original.jobs)
    free_order = bill(original, (unrestricted, unrestricted), steps, extra=True)
    print("41-bit distinct bound for either list, integration", round(free_order[1], 6))
    block_prices = {}
    for windows in (WINDOWS, PRIMARY_WINDOWS, (9*WINDOWS+7)//8):
        n, grants, prior, target, score = crossing(original, windows)
        assert delivery(n+1, density, windows)[0] > score
        case = depth.budget(density, n, grants, windows, fees)
        limits = blocks(n)
        totals = ceilings(sorted_bits, limits)
        work = tuple(power_ms(total, n) for total in totals)
        pilot, full = bill(case, work, steps, extra=True)
        costs = stress(case, work, steps, windows, extra=True)
        block_prices[windows] = costs
        savings = [before-after for before, after in zip(ref, costs, strict=True)]
        print("Windows, bits, jobs, grants, saved jobs, missing",
              windows, round(depth.depth(windows), 10), n, grants, original.jobs-n, round(loss(n), 9))
        print("Previous, target, delivered", *(round(v, 15) for v in (prior, target, score)))
        print("Deadline, height, summed heights", limits[-1][1],
              sorted_bits[limits[-1][1]-1], *totals)
        print("Pilot, integration, % saved, speedup",
              round(pilot, 6), round(full, 6), round(100*savings[0]/ref[0], 8), round(ref[0]/costs[0], 9))
        print("Years saved nominal, higher screen, slower arithmetic, both",
              *(round(v, 6) for v in savings))
        compare_exact(keys, case, steps, windows, ref, costs[0])
        if windows == PRIMARY_WINDOWS:
            if density == 1:
                assert n == PRIMARY_JOBS
                print("Fixed primary quota at 99% and 95% density",
                      *(round(delivery(n, d, windows)[0], 12) for d in (D(".99"), D(".95"))))
            print("Primary gate", original.jobs-n >= 1500 and savings[0] >= 20
                  and (density < D(".99") or savings[-1] > 0))
            alt_n, alt_grants, _, _, alt_score = crossing(original, windows, inverse=True)
            alt = depth.budget(density, alt_n, alt_grants, windows, fees)
            alt_work = tuple(power_ms(t, alt_n) for t in ceilings(sorted_bits, blocks(alt_n)))
            alt_cost = max(bill(alt, alt_work, steps, extra=True))
            print("Extra inverse-height assumption, jobs, grants, delivery, cost",
                  alt_n, alt_grants, round(alt_score, 15), round(alt_cost, 6))
    increment = depth.late_bill(PRIMARY_WINDOWS)-depth.late_bill(WINDOWS)
    change = [a-b for a, b in zip(block_prices[WINDOWS], block_prices[PRIMARY_WINDOWS], strict=True)]
    tie = (increment+change[0])*depth.YEAR/(PRIMARY_WINDOWS-WINDOWS)
    print("Deeper vs same blocks, nominal and stressed savings, tie seconds per window",
          *(round(g, 6) for g in change), round(tie, 12))


def main():
    controls()
    columns, rows, live = active()
    ordered, order = heights(columns, rows, live)
    limits = blocks(1_618_070)
    audit = ceilings(ordered, limits)
    assert audit == (537_877_912_841_130, 537_866_124_801_355)
    print("Independent summed-height check", *audit)
    # Exercise actual indexed selection with synthetic eligibility patterns.
    flags = np.ones(POPULATION, dtype=bool)
    started = monotonic()
    for flip in (False, True):
        if flip:
            flags[order[:limits[0][1]]] = False
        chosen = select(order, flags, limits)
        assert len(chosen) == 1_618_070-int(flip)*BLOCK
        offset = limits[0][1] if flip else 0
        assert np.array_equal(chosen, order[offset:offset+len(chosen)])
    print("Two full-size synthetic selections, seconds", round(monotonic()-started, 5))
    del flags, chosen
    keys = shallow_dispatch(phase_keys(columns, rows, live), order, PRIMARY_JOBS)
    del order, columns, rows, live
    phases, hist, steps, schedules = inputs()
    with redirect_stdout(None):
        fees = parity.overheads(phases, D("23.362664"))
    for old, _ in schedules:
        assert depth.budget(old.density, old.jobs, old.starts, WINDOWS, fees) == old
        compare(old, ordered, keys, fees, steps, phases, hist)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the order, arithmetic and pricing checks")
    with localcontext() as decimal, ctx.workprec(224):
        decimal.prec = 60
        main()
