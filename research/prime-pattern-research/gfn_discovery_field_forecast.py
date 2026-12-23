"""Estimate field loss rates on the older grid before opening the next band."""

from argparse import ArgumentParser
from collections import defaultdict
from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from math import log, log2
from time import perf_counter

from flint import arb, ctx, fmpz
import numpy as np

from gfn_discovery_parity_grid import SIZE, VARIABLE, axis, clusters, screen, select, unpack
from gfn_discovery_parity_inventory import STEP, direct, inventory, raw_hits
from gfn_discovery_parity_siblings import REVERSE_MASK, digest, null_bound
from gfn_discovery_signed_middle_price import CASES, FEES, STEPS, WINDOWS, baseline, blocks
from gfn_size_conditioning import singleton
from structure import progression_primes


FROZEN = {
    40: "1aa2a4c0e22edad7c8c8e95eb78a7a1a96c0fef7db7a170a1f5c3e28f521e6f3",
    41: "334bd66e687f525afe44e1f658f01423c1c42f6814b1c9e257f43fd9126c4e1e",
}
SCREEN42 = "73d3cb3efa5893a91e2070a167fa1a276f271dae3e9d155054e7d251177a549c"


def field_counts(columns, rows, live):
    """Count cells using each prime via the two small axis marginals."""
    counts = np.zeros(len(VARIABLE), dtype=np.int64)
    for (_, triple), total in zip(columns, live.sum(axis=0), strict=True):
        counts[list(triple)] += total
    for row, total in zip(rows, live.sum(axis=1), strict=True):
        counts[list(row.pair)] += total
    assert counts.sum() == 5*live.sum()
    return counts


def flag(columns, rows, initial_counts, live):
    remaining = field_counts(columns, rows, live)
    assert np.all(initial_counts > 0) and np.all(remaining <= initial_counts)
    lost = initial_counts-remaining
    rates = (lost << 32) // initial_counts
    by_column = np.array([sum(rates[list(group)]) for _, group in columns])
    by_row = np.array([sum(rates[list(row.pair)]) for row in rows])
    groups = defaultdict(list)
    for i, row in enumerate(rows):
        groups[row.d].append(i)
    flagged = np.zeros_like(live)
    for d in sorted(groups):
        indices = np.array(groups[d])
        local, j = np.nonzero(live[indices])
        i = indices[local]
        priority = ((i*SIZE+j)*2654435761 + 20261222) % (1 << 32)
        chosen = np.lexsort((priority, -(by_row[i]+by_column[j])))[:len(i)//20]
        flagged[i[chosen], j[chosen]] = True
    assert len(groups) == 61 and not np.any(flagged & ~live)
    return flagged, groups


def advance(columns, rows, live, b, *, first_divisors=None):
    """Optionally record the first divisor of each newly eliminated live cell."""
    assert b in (40, 41)
    if first_divisors is not None:
        if first_divisors.shape != live.shape or first_divisors.dtype != np.uint64:
            raise ValueError("Expected one uint64 divisor slot per grid cell")
        first_divisors.fill(0)
    start = perf_counter()
    lo, hi = 1 << b, 2 << b
    primes = [q for q in progression_primes(STEP, hi) if q > lo]
    assert primes == [q for q in range(lo+1, hi, STEP) if fmpz(q).is_prime()]
    raw = raw_hits(columns, rows, primes, band41=b == 40, band42=b == 41)
    after = live.copy()
    sample = {0, len(primes)//2, len(primes)-1}
    offset = strikes = 0
    original = live.ravel()
    for index, q in enumerate(primes):
        count = int(raw[offset])
        hits = raw[offset+1:offset+1+count]
        offset += count+1
        assert len(hits) == count
        if count:
            assert hits[-1] < SIZE**2 and np.all(hits[:-1] < hits[1:])
            strikes += int(original[hits].sum())
            if first_divisors is not None:
                first_divisors.flat[hits[after.flat[hits]]] = q
            after.flat[hits] = False
        if index in sample:
            assert hits.tolist() == direct(columns, rows, q)
    assert offset == len(raw)
    print("Cut, primes, raw hits, live strikes, remaining, SHA256, seconds",
          b+1, len(primes), offset-len(primes), strikes, after.sum(),
          digest(after), round(perf_counter()-start, 6))
    return after, primes


def compare(b, groups, before, flagged, after, primes):
    removed = before & ~after
    total = int(removed.sum())
    observed = int((removed & flagged).sum())
    count = int(flagged.sum())
    expected = squares = 0.0
    rng = np.random.Generator(np.random.PCG64(20261222600+b))
    draws = np.zeros(8191, dtype=np.int64)
    for d in sorted(groups):
        indices = groups[d]
        n = int(before[indices].sum())
        h = int(flagged[indices].sum())
        y = int(removed[indices].sum())
        assert h == n//20
        expected += h*y/n
        squares += h*(1-h/n)
        draws += rng.hypergeometric(y, n-y, h, len(draws))
    p, covariance = null_bound(primes, sorted(groups))
    second = {40: 28_105_598, 41: 26_824_607}[b]
    variance = p*(1-p)*squares + covariance*(second-int(before.sum()))
    difference = observed-expected
    bound = variance/(variance+difference**2) if difference > 0 else 1
    tail = (1+np.count_nonzero(draws >= observed))/(len(draws)+1)
    keep = int(before.sum())-count
    print("Cut, removals, flagged removals, matched expected, ratio, recall %",
          b, total, observed, expected, observed/expected, 100*observed/total)
    print("Survivors discarded, retained, matched retained, direct retained at same quota",
          count-observed, keep-total+observed, keep-total+expected, min(keep, int(after.sum())))
    print("Variance cap, Cantelli, shuffle mean, SD and upper tail",
          variance, bound, draws.mean(), draws.std(ddof=1), tail)
    if b == 40:
        return difference > 0
    return observed >= 1.05*expected and bound <= .05 and tail <= .005


def sensitivity(before, flagged, after):
    """Extrapolate two rates as a stress test of a persistent group effect."""
    depth = 44+log2(WINDOWS)
    pooled = log(int(before.sum())/int(after.sum()))
    projected = []
    for selected in (flagged, before & ~flagged):
        leaving = int((after & selected).sum())
        intensity = log(int(selected.sum())/leaving)/pooled
        rate = singleton(blocks.HEIGHT, arb(depth), arb(intensity))
        supply = leaving*(42/depth)**intensity
        projected.append((supply, float(rate)))
        print("Persistent intensity, implied count and per-million prime rate",
              intensity, supply, 1e6*float(rate))
    total = sum(n for n, _ in projected)
    average = sum(n*p for n, p in projected)/total
    print("Projected retained/all lift, transient lift, perfect-flag ceiling at same counts",
          projected[1][1]/average, 1, total/projected[1][0])


def price(columns, rows, live, flagged):
    """Conservative sensitivity if every remaining job had a 5% prime premium."""
    reference, old = baseline(D(1))
    target, _ = blocks.delivery(reference.jobs, D(1), WINDOWS)
    density = D("1.05")
    low, high = 1_500_000, reference.jobs
    while low+1 < high:
        mid = (low+high)//2
        if blocks.delivery(mid, density, WINDOWS)[0] >= target:
            high = mid
        else:
            low = mid
    score, grants = blocks.delivery(high, density, WINDOWS)
    assert blocks.delivery(high-1, density, WINDOWS)[0] < target <= score
    ordered, order = blocks.heights(columns, rows, live)
    kept = ordered[~flagged[live][order]]
    limits = blocks.blocks(high)
    assert limits[-1][1] <= len(kept)
    print("Retained shallow cells, required final prefix, shortage bound",
          len(kept), limits[-1][1], blocks.loss(high))
    # All prior screen and integration fees apply. Density changes only the
    # number of jobs and grants. Use the nominal tariff for the new quota.
    base_work = tuple(blocks.power_ms(x, reference.jobs) for x in CASES[D(1)][2:4])
    base = blocks.bill(reference, base_work, STEPS, extra=True)
    case = blocks.depth.budget(D(1), high, grants, blocks.depth.EARLY, FEES)
    for name, heights in (("uniform uplift", ordered), ("skip flags", kept)):
        work = tuple(blocks.power_ms(x, high) for x in blocks.ceilings(heights, limits))
        cost = blocks.bill(case, work, STEPS, extra=True)
        years = max(o+c-b for o, c, b in zip(old, cost, base, strict=True))
        print(name, "jobs, grants, score, years, saved, speedup", high, grants,
              round(score, 15), round(years, 6), round(max(old)-years, 6),
              round(max(old)/years, 8))
    print("Same smaller quota with original odds", round(blocks.delivery(high, D(1), WINDOWS)[0], 15))


def main():
    if not __debug__:
        raise RuntimeError("enable the inventory and selection checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--validate", action="store_true")
    args = cli.parse_args()
    start = perf_counter()
    columns = axis()
    rows = select(columns)
    with redirect_stdout(None):
        masks = screen(columns, rows)
        live40 = unpack(inventory(columns, rows, masks))
    initial = unpack(masks)
    live41, first_primes = advance(columns, rows, live40, 40)
    assert digest(live41) == REVERSE_MASK
    print("Training census seconds", round(perf_counter()-start, 6))
    start = perf_counter()
    initial_counts = field_counts(columns, rows, initial)
    print("Initial field range, unused", min(initial_counts), max(initial_counts),
          np.count_nonzero(initial_counts == 0))
    predictions = {}
    for b, live in ((40, live40), (41, live41)):
        flagged, groups = flag(columns, rows, initial_counts, live)
        predictions[b] = flagged
        print("Cut, live, flagged, digest", b, live.sum(), flagged.sum(), digest(flagged))
        assert digest(flagged) == FROZEN[b]
    print("Scoring seconds", round(perf_counter()-start, 6), flush=True)
    if not args.validate:
        return
    live42, next_primes = advance(columns, rows, live41, 41)
    assert digest(live42) == SCREEN42 and live42.sum() == 3_603_715
    prior = compare(40, groups, live40, predictions[40], live41, first_primes)
    fresh = compare(41, groups, live41, predictions[41], live42, next_primes)
    print("Pass both comparisons", prior and fresh)
    packed = np.packbits(live42, axis=1, bitorder="little")
    clusters(columns, rows, [int.from_bytes(row, "little") for row in packed])
    with localcontext() as decimal, ctx.workprec(224):
        decimal.prec = 60
        sensitivity(live41, predictions[41], live42)
        price(columns, rows, live41, predictions[41])


if __name__ == "__main__":
    main()
