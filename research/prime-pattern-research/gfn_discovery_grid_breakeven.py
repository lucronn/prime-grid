"""Break-even survivor enrichment for the deeper, measured parity screen."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext

from flint import ctx

import gfn_discovery_parity_grid as grid
import gfn_discovery_parity_tariff as tariff
from gfn_discovery_parity_inventory import MASKS, STEP, raw_hits
from gfn_discovery_parity_siblings import REVERSE_MASK, digest
from gfn_discovery_parity_tariff import blocks

CACHED = D(".086546788")
SETUP = D(".353919623")
SHALLOW = blocks.PRIMARY_WINDOWS
DEEP = dict(tariff.window_counts())["11/4"]
# Independent reverse join on the last partial band, before finishing 41 bits.
PARTIAL_MASK = "587eda495e6eb7d779fa710a1a1f6c0f5f32e477f3e372323284ca4d587560c5"


def threshold(n, target):
    """Hold the deeper budget fixed and solve for the density multiplier."""
    low, high = D(".95"), D(1)
    for _ in range(45):
        mid = (low+high)/2
        if blocks.delivery(n, mid, DEEP)[0] < target:
            low = mid
        else:
            high = mid
    assert blocks.delivery(n, low, DEEP)[0] < target <= blocks.delivery(n, high, DEEP)[0]
    return high


def inventory(lift):
    """Replay the previously opened 32–41 bit bands at a common depth ratio."""
    columns = grid.axis()
    rows = grid.select(columns)
    live = grid.unpack(grid.screen(columns, rows))
    moduli = grid.progression_primes(STEP, 1 << 41)
    masks = {**MASKS, 41: REVERSE_MASK}
    print("Start bits, before, cutoff, primes, remaining, panel ratio gain (%), full band")
    for start, stop in ((32, 40), (40, 41)):
        primes = [q for q in moduli if 1 << start < q < 1 << stop]
        raw = raw_hits(columns, rows, primes, band41=start == 40)
        cursor = offset = 0
        for bits in range(start, stop):
            before = int(live.sum())
            cutoff = int(D(2)**(bits*lift))
            assert 1 << bits < cutoff < 1 << (bits+1)
            counts = []
            first = cursor
            for limit in (cutoff, 1 << (bits+1)):
                while cursor < len(primes) and primes[cursor] <= limit:
                    size = int(raw[offset])
                    hits = raw[offset+1:offset+1+size]
                    assert len(hits) == size
                    live.flat[hits] = False
                    cursor += 1
                    offset += 1+size
                counts.append((cursor-first, int(live.sum())))
                if bits == 40 and limit == cutoff:
                    assert cutoff == 1_759_965_884_928 and counts[-1] == (11_289, 3_721_879)
                    assert digest(live) == PARTIAL_MASK
            checked, remaining = counts[0]
            print(bits, before, cutoff, checked, remaining,
                  round(100*(D(before)/remaining-1), 7), counts[1][1])
            if bits+1 in masks:
                assert digest(live) == masks[bits+1]
        assert offset == len(raw) and cursor == len(primes)
    return columns, rows, live


def check():
    lift = blocks.depth.depth(DEEP)/blocks.depth.depth(SHALLOW)
    heights = blocks.heights(*inventory(lift))[0]
    with redirect_stdout(None):
        phases, _, steps, _ = blocks.inputs()
        fees = blocks.parity.overheads(phases, D("23.362664"))

    def price(n, windows):
        score, grants = blocks.delivery(n, D(1), windows)
        limits = blocks.blocks(n)
        totals = blocks.ceilings(heights, limits)
        work = tuple(blocks.power_ms(total, n) for total in totals)
        case = tariff.budget(D(1), n, grants, windows, fees)
        costs = blocks.bill(case, work, steps, extra=True)
        late = tariff.late_bill(windows)
        slow = blocks.bill(case, work, steps, extra=True, slowdown=D("1.05"))
        plan = tariff.Plan("check", windows, n, grants, score, max(costs)-late, max(slow)-late)
        return plan.costs(CACHED, SETUP, True)[0], score, grants

    n = 1_591_069
    shallow, target, _ = price(blocks.PRIMARY_JOBS, SHALLOW)
    deep, score, grants = price(n, DEEP)
    assert round(shallow, 6) == D("96481.882261") and round(deep, 6) == D("95767.681020")
    assert price(n-1, DEEP)[1] < target <= score
    assert len(blocks.blocks(n)) == 16 and grants == 3_169_437
    for jobs in (n, 1_607_141, 1_675_575):
        limits = blocks.blocks(jobs)
        last = limits[-1][1]
        print("Jobs, blocks, expected shortage bound, rank, height, sums",
              jobs, len(limits), round(blocks.loss(jobs), 12), last, heights[last-1],
              *blocks.ceilings(heights, limits))

    # Reprice the full deeper schedule at the earlier budget, including the
    # switch to 17 blocks at 1,600,001 jobs and the revised retry quotas.
    low, high = n, blocks.PRIMARY_JOBS
    while high-low > 1:
        mid = (low+high)//2
        if price(mid, DEEP)[0] <= shallow:
            low = mid
        else:
            high = mid
    assert price(low, DEEP)[0] <= shallow < price(high, DEEP)[0]
    print("Shallow, deep, target, score", round(shallow, 9), round(deep, 9),
          round(target, 15), round(score, 15))
    for jobs in (low, high):
        total, _, grants = price(jobs, DEEP)
        print("Bracketing jobs, grants, years", jobs, grants, round(total, 9))
    critical = threshold(low, target)
    print("Modeled and break-even relative improvement (%)",
          round(100*(lift-1), 9), round(100*(critical*lift-1), 9))
    print("Relative density decline to tie depth, to cross 50% at nominal quota (%)",
          round(100*(1-critical), 9), round(100*(1-threshold(n, D(".5"))), 9))
    assert blocks.delivery(blocks.PRIMARY_JOBS, 1/lift, DEEP)[0] >= target
    print("Fixed deeper quota at shallow per-test odds", blocks.delivery(n, 1/lift, DEEP)[0])
    print("Deeper cost at old count if odds stay flat", price(blocks.PRIMARY_JOBS, DEEP)[0])
    extra_batches = (DEEP-tariff.EARLY+63)//64 - (SHALLOW-tariff.EARLY+63)//64
    print("Additional batches, extra seconds per batch to tie",
          extra_batches, (shallow-deep)*tariff.YEAR/extra_batches)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable inventory and budget assertions")
    with localcontext() as decimal, ctx.workprec(224):
        decimal.prec = 60
        check()
