"""Check the economics of deleting certified composites from a fixed queue."""

from decimal import Decimal as D, localcontext
from itertools import product
from time import process_time

from flint import ctx
import numpy as np

from gfn_discovery_field_forecast import SCREEN42, advance, digest
from gfn_discovery_grid_breakeven import CACHED, SETUP, SHALLOW
from gfn_discovery_parity_grid import N, SIZE
from gfn_discovery_parity_tariff import EARLY, MARGIN, MAX_WINDOWS, YEAR
from gfn_discovery_signed_middle_price import CASES, FEES, STEPS, WINDOWS, blocks


# Reverse-axis checks on the two partial bands, keyed by their starting depths.
REVERSE = {
    SHALLOW: ("4cf20cb2763f2d923e4aa3517cf316323a151be3ccbb3a2b9072461fff3fbd3c", 27_486),
    WINDOWS: ("d8d41362d92034ebd250d576a4be50e4717eb40db6dc8b77912edeb03c63c80c", 1_673),
}


def proper_divisor(base, exponent, q):
    """A false or absent report leaves the original job in the queue."""
    return (1 < q < (1 << 83) and (base.bit_length()-1)*exponent >= q.bit_length()
            and pow(base, exponent, q) == q-1)


def retain_prefixes(jobs, discard, checkpoints):
    """Translate each original checkpoint, retaining the order of all survivors."""
    keep = ~discard
    ranks = np.flatnonzero(keep)
    return jobs[ranks], ranks.searchsorted(checkpoints)


def controls():
    assert proper_divisor(10, 4, 73)
    assert not any(proper_divisor(10, 4, q) for q in (0, 1, 71, 10001, 1 << 83))
    cases = 0
    for n in range(1, 9):
        jobs = np.arange(n)
        for states in product(range(3), repeat=n):
            flags = np.array(states)
            # 0 is an unmarked composite, 1 a prime, 2 a certified composite.
            shorter, ends = retain_prefixes(jobs, flags == 2, np.arange(n+1))
            for k, end in enumerate(ends):
                assert np.array_equal(np.flatnonzero(flags[:k] == 1),
                                      shorter[:end][flags[shorter[:end]] == 1])
            cases += 1
    print("Exhaustive lists", cases)


def allowance(jobs, grants):
    """Remove one job at a lower bound on work, holding all retry grants fixed."""
    # W < 2^381 in the predecessor proof. The plain phase is v2(d)*N-1.
    plain = 9*N-1
    total = 332_192_807-383
    mixed = total-plain
    assert mixed >= STEPS[0] and N-1 >= STEPS[1]
    work = mixed*blocks.RATES[0]+plain*blocks.RATES[1]

    def bills(n):
        case = blocks.depth.budget(D(1), n, grants, EARLY, FEES)
        return blocks.bill(case, (work*n, work*n), STEPS, extra=True)

    saved = tuple(x-y for x, y in zip(bills(jobs), bills(jobs-1), strict=True))
    print("Deleted job allowance in seconds, pilot and integration", *(x*YEAR for x in saved))
    return min(saved)


def charges(start, end):
    added = end-start
    setup = ((added+63)//64)*SETUP+86400
    return tuple((added*CACHED*MARGIN**2*stress+setup)/YEAR for stress in (1, MARGIN))


def compare(columns, rows, original, divisors, order, start, end, n, planned):
    ratio = blocks.depth.depth(end)/blocks.depth.depth(start)
    cutoff = int(D(2)**(41*ratio))
    assert (1 << 41) < cutoff < (1 << 42)
    full = np.flatnonzero(original).astype(np.int32)
    divisors_live = divisors.ravel()[full]
    assert np.count_nonzero(divisors_live) == 88_796
    in_band = (divisors_live > 0) & (divisors_live <= cutoff)
    partial = original.copy()
    partial[original] = ~in_band
    assert digest(partial) == REVERSE[start][0]
    jobs = full[order[:n]]
    marked = in_band[order[:n]]
    start_time = process_time()
    discard = np.zeros(n, dtype=bool)
    for pos in np.flatnonzero(marked).tolist():
        i, j = divmod(int(jobs[pos]), SIZE)
        base = rows[i].key*columns[j][0]
        discard[pos] = proper_divisor(base, N, int(divisors[i, j]))
    assert np.array_equal(marked, discard)
    checkpoints = n-np.array(blocks.RECOVERY.GAPS)
    retained, ends = retain_prefixes(jobs, discard, checkpoints)
    assert np.array_equal(ends, checkpoints-np.cumsum(discard)[checkpoints-1])
    removed = n-len(retained)
    assert removed == REVERSE[start][1]
    print("Verification and compaction CPU seconds", process_time()-start_time)
    print("Depths, cutoff, all removed, prefix, prefix removed, retained",
          blocks.depth.depth(start), blocks.depth.depth(end), cutoff, in_band.sum(),
          n, removed, len(retained))
    print("Retained at original checkpoints", *ends)
    print("Excess over modeled deletion count", removed-planned)
    grants = blocks.delivery(n, D(1), start)[1]
    saving = allowance(n, grants)
    print("Retry grants kept", grants)
    for charge in charges(start, end):
        needed = int(charge/saving)+1
        assert (needed-1)*saving <= charge < needed*saving
        print("Added T4-years, threshold, percent, net at modeled and observed removal counts",
              round(charge, 9), needed, round(100*needed/n, 6),
              round(planned*saving-charge, 6), round(removed*saving-charge, 6))


def run():
    controls()
    columns, rows, original = blocks.active()
    assert max((r.d & -r.d).bit_length()-1 for r in rows) == 9
    divisors = np.zeros(original.shape, dtype=np.uint64)
    final, _ = advance(columns, rows, original, 41, first_divisors=divisors)
    assert digest(final) == SCREEN42 and np.array_equal(divisors != 0, original & ~final)
    n = CASES[D(1)][0]
    height_order = blocks.heights(columns, rows, original)[1]
    compare(columns, rows, original, divisors, height_order, SHALLOW, WINDOWS,
            blocks.PRIMARY_JOBS, blocks.PRIMARY_JOBS-n)
    del height_order
    order = blocks.phase_keys(columns, rows, original).argsort(kind="stable")
    compare(columns, rows, original, divisors, order, WINDOWS, MAX_WINDOWS,
            n, n-1_589_340)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the divisor, rank and accounting checks")
    with localcontext() as decimal, ctx.workprec(224):
        decimal.prec = 60
        run()
