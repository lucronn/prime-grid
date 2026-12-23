"""Replay archived T4 slice timings and price hypothetical savings at ordinary exits."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from hashlib import sha256
import json

from flint import arb, ctx

import gfn_joint_exposure as exposure
import gfn_ring_sustained_replay as sustained
from gfn_checks import SPAN, lengths
from gfn_discovery import INTERVALS, MIXED, PLAIN
from gfn_grid_t4 import CASES, divisor
from gfn_inverse_price import PREMIUM, YEAR, carry
from gfn_packing_floor import paired_counts
from gfn_phase_transfer import HIST
from gfn_warp_vector_replay import O, P, V, means, prices


ARCHIVE = {
    "four": ("cfb64521e0dc4b78b0b6d2611cf66051",
             "0c1ff9e70fca1b21fbf6b52cc628da7baa403d3b1cef3a238a72a39cb9fdb793"),
    "one": ("0c386b95c9004fcab689690c705d7445",
            "b1e53182f4cd126ae1f2549b0d75461ddbff349a5b8f01eeccdd10b3643dd107"),
}
SLICES = (33, 32)
BLOCKS = (MIXED, PLAIN)
YEAR_MS = 1000*YEAR


def ceil_div(n, width):
    return (n+width-1)//width


def exits(steps, shift):
    mixed = steps-(shift*carry.L-1)
    start = count = 0
    for size in lengths(steps, PLAIN):
        count += ceil_div(size, MIXED if start < mixed else PLAIN)
        start += size
    assert start == steps
    return count


def counts():
    for q, block in zip(SLICES, BLOCKS, strict=True):
        regular, remainder = divmod(SPAN-1, block)
        first = remainder+1
        split = regular*ceil_div(block, q)+ceil_div(first, q)
        print("Width, first, regular, exits, publications, short cuts",
              block, first, regular, regular+1, regular+2, split)
    lower, upper = carry.MIN_STEPS, carry.MIXED+carry.PLAIN
    cut = (INTERVALS-1)*SPAN
    assert cut-SPAN+PLAIN < lower < cut < cut+PLAIN+1 < upper < cut+SPAN
    # Between these changes of layout, each tail length is nondecreasing.
    edges = (lower, cut-1, cut, cut+1, cut+PLAIN, cut+PLAIN+1, upper)
    bounds = [exits(t, 4+a) for a in range(len(HIST)) for t in edges]
    print("Shift-four envelope", min(bounds), max(bounds))
    for point in ARCHIVE:
        shift, odd, _ = CASES[point]
        log_steps = carry.L*arb(odd << shift).log_base(2)-arb(2*divisor(point)).log_base(2)
        steps = int(log_steps.floor().unique_fmpz())
        print(point, "steps, protected exits", steps, exits(steps, shift))


def reference(point):
    """Recover the fourth block's validated three-arm rows omitted from the scored data."""
    attempt, digest = ARCHIVE[point]
    path = sustained.parser.RACE/("cuda-gfn-ring-sustained-"+point)/attempt/"report.json"
    raw = path.read_bytes()
    assert sha256(raw).hexdigest() == digest
    lines = json.loads(raw)["trial"].splitlines()
    for phase, q in enumerate(SLICES):
        start, = [i+1 for i, line in enumerate(lines) if line.startswith(f"BLOCK {phase} 3 ")]
        rows = [line.split() for line in lines[start:start+6]]
        assert all(row[0] == "SLICE" and int(row[3]) == 2*q for row in rows)
        yield tuple(sum(D(row[4+arm]) for row in rows)/6 for arm in (O, P, V))


def seam_ms(ordinary, ring, q):
    return (ordinary-ring)*q/(q-1)


def timings(runs, rates):
    estimates = {}
    for point, run in zip(ARCHIVE, runs, strict=True):
        estimates[point] = []
        for phase, long in enumerate(reference(point)):
            q = SLICES[phase]
            rows = run.scored(phase)
            assert len(rows) == 72 and all(row.count == q for row in rows)
            short = means(rows, (O, P, V))
            delta = seam_ms(short[O], short[V], q)
            estimates[point].append(delta)
            changes = [100*(1-long[V]*short[a]/(short[V]*long[a])) for a in (O, P)]
            expected = 100*delta/(2*q*short[V])
            print(point, q, "short and long OPV ms", *(round(x, 8) for x in (*short, *long)))
            print("Seam ms, doubling vs O/P and predicted %", round(delta, 9),
                  *(round(x, 8) for x in (*changes, expected)))
    estimates["priced"] = [seam_ms(o, v, q) for o, v, q in
                           zip(rates[O], rates[V], SLICES, strict=True)]
    return estimates


def budget(case, extra, fees, estimates):
    rates, draw, export = fees
    ring = rates[V]
    bill = case.price(*ring, draw, export)
    earlier = case.price(exposure.cyclic.MIXED, exposure.cyclic.PLAIN).total+extra
    total = bill.total+extra
    gap = total-earlier
    assert ring[1] > ring[0]
    moved = case.high*carry.L
    retry = PREMIUM*case.retries
    paid = (case.jobs*carry.MIXED-case.width-moved, case.jobs*carry.PLAIN+moved+retry*SPAN)
    phase_costs = [n*v/YEAR_MS for n, v in zip(paid, ring, strict=True)]
    assert abs(sum(phase_costs)-bill.phases) < D("1e-40")
    spans = case.jobs*INTERVALS+retry
    ends = ceil_div(SPAN, PLAIN)
    protected = spans*ends
    short = sum(D(n)/q for n, q in zip(paid, SLICES, strict=True))
    print("Density, jobs, retries, score", case.density, case.jobs, case.retries, round(case.score, 12))
    print("Earlier, V, phases, gap years", *(round(x, 6) for x in (earlier, total, bill.phases, gap)))
    print("Draw and export years, years per additional ms/exit",
          round(spans*(ends*draw+(ends+1)*export)/YEAR_MS, 6), round(protected/YEAR_MS, 6))
    print("Short equivalents, protected cap, removed %, break-even ms",
          round(short, 3), protected, round(100*(1-protected/short), 6),
          round(gap*YEAR_MS/(short-protected), 6))
    for label, deltas in estimates.items():
        adjusted = [v-d*(D(1)/q-D(1)/b) for v, d, q, b in
                    zip(ring, deltas, SLICES, BLOCKS, strict=True)]
        # One short leading transition per span plus one mixed/plain crossing per job.
        surcharge = (spans+case.jobs)*max(deltas)/YEAR_MS
        cost = case.price(*adjusted, draw, export).total+extra+surcharge
        print(label, "ms/exit and potential years, saving %, speedup",
              *(round(x, 9) for x in (*deltas, total-cost, 100*(1-cost/total), total/cost)))
    # Separate paired-operation sensitivity from gfn_scale_projection.price().
    fraction = 12/(paired_counts(11)[0]+3*11*20+D(13*11)/2)
    short_cost = sum(c/q for c, q in zip(phase_costs, SLICES, strict=True))
    for label, excluded in (("short", short_cost), ("protected", protected*max(ring)/YEAR_MS)):
        eligible = bill.phases-excluded
        print(label, "compact proxy years, exit penalty, required interior %",
              round(eligible*fraction, 6), round(excluded*fraction, 6), round(100*gap/eligible, 8))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable receipt checks")
    with localcontext() as context, ctx.workprec(192):
        context.prec = 60
        counts()
        with redirect_stdout(None):
            prior = sustained.previous()
            runs = [sustained.parser.replay(point, key) for point, (key, _) in ARCHIVE.items()]
            assert all(sustained.evaluate(run) for run in runs)
            fees = prices(runs, prior)
            plans = exposure.study()
        estimates = timings(runs, fees[0])
        for case, extra in plans:
            budget(case, extra, fees, estimates)
