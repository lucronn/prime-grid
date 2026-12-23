"""Compare the frozen eleven- and nine-release calendars at paired T4 prices."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from json import loads
from statistics import mean

from prime_norm_window_wheel_quarticpanel import DEPTHS, ENDS, SLOTS, cost, even


# The first 53 bins and the probability checks are frozen in quarticmargin.md.
# The TF17 proportion is a pricing proxy, not a measured mix after TF52–60.
PREFIX_TF17 = 9_117_194
EXTRA_RAW = 108_940_267
YEAR = cost.q.YEAR
FAST = D(".8")
SLOW = D("1.6")


def calendar(plan, ns, charges):
    years, cpu, gpu, other, squares = cost.calendar(plan, ns, charges)
    assert abs(years-cost.forward(plan, ns, charges)) < D("1e-24")
    return years, cpu, gpu, other, squares


def margins(plan, target, charges, even_share, odd):
    """Hold the eleven-release target fixed, varying one mixed-plan price at a time."""
    primary, fixed, handoff = charges
    budget = target*YEAR-fixed-handoff*sum(SLOTS)
    squares = sum(slots*(4*cost.q.last(end-1)-1) for _, end, slots, _ in plan)
    scan_limit = even_limit = D("Infinity")
    for (start, done), (unit, before) in zip(cost.releases(plan, 0), cost.releases(plan, 1),
                                              strict=True):
        assert done == before and unit > start
        remaining = squares-done
        scan_limit = min(scan_limit, (budget-start-primary*remaining)/(unit-start))
        blend_limit = (budget-start-SLOW*(unit-start))/remaining
        even_limit = min(even_limit, (blend_limit-(1-even_share)*odd)/even_share)
    scan = price = premium = "infeasible"
    if scan_limit >= 0:
        assert abs(cost.forward(plan, scan_limit, charges)-target) < D("1e-24")
        scan = round(scan_limit, 7)
    if even_limit >= 0:
        at_limit = odd+even_share*(even_limit-odd)
        assert abs(cost.forward(plan, SLOW, (at_limit, fixed, handoff))-target) < D("1e-24")
        price = round(1000*even_limit, 7)
        premium = round(100*(even_limit/odd-1), 5)
    print("Break-even vs odd .8 ns, scan ns or even ms at 1.6 ns, premium %", scan, price, premium)


def price(odd_ms, even_ms, build_seconds, odd_setup=None, even_setup=None):
    """Charge the entire paired build per candidate. Setup arguments are seconds."""
    with localcontext() as ctx:
        ctx.prec = 55
        odd, added, build = map(lambda value: D(str(value)), (odd_ms, even_ms, build_seconds))
        if not all(x.is_finite() and x > 0 for x in (odd, added, build)):
            raise ValueError("Expected positive finite timings")
        odd /= 1000
        added /= 1000
        original = next(c for mode, bits, _, c in loads(cost.CACHE.read_text())
                        if (mode, bits) == cost.KEY)
        with redirect_stdout(None):
            old = cost.frozen_plan(original, revised=True)
            samples, fixed, handoff = cost.read(even.OUTER)
        mixed = [(k, end, slots, None) for k, end, slots in zip(DEPTHS, ENDS, SLOTS, strict=True)]
        even_count = PREFIX_TF17-sum(original[:ENDS[-1]])
        assert even_count == 4_529_005
        share = D(even_count)/PREFIX_TF17
        blend = odd+share*(added-odd)
        setup = handoff-cost.CHARGES[2]
        setup_old = setup if odd_setup is None else D(str(odd_setup))
        setup_even = setup if even_setup is None else D(str(even_setup))
        if not all(x.is_finite() and x >= 0 for x in (setup_old, setup_even)):
            raise ValueError("Expected finite nonnegative setup seconds")
        setup_mix = setup_old+share*(setup_even-setup_old)

        # cost.read verifies the archived pilot and charges the wide independent
        # base-six proof, TF17, transfers and reserve. Replace its build charges.
        archive = loads((cost.ARCHIVE/even.OUTER/"report.json").read_text(), parse_float=D)
        pilot_build = archive["build_seconds"]
        extra = D(EXTRA_RAW)/1000+D(8*EXTRA_RAW)/cost.m.RATE
        proof = D("1.120")+setup+(4*(cost.q.START+cost.LENGTH-1)-1)*mean(samples[0])*33/28
        pilot = mean(samples[4])
        pilot_old = cost.forward(old, FAST, (pilot, fixed, handoff))
        pilot_new = cost.forward(mixed, SLOW, (pilot, fixed+extra+316*pilot_build, handoff))
        print("Replayed pilot, odd .8 ns, mixed 1.6 ns, saved %",
              round(pilot_old, 2), round(pilot_new, 2), round(100*(1-pilot_new/pilot_old), 6))
        fixed -= 318*pilot_build
        slot = cost.CHARGES[2]+build
        baseline = odd, fixed, slot+setup_old
        typical = blend, fixed+extra, slot+setup_mix
        # Upper envelope over all allocations to the two supplied prices.
        upper = max(odd, added), fixed+extra, slot+max(setup_old, setup_even)
        print("TF17 even proxy %, odd/even/mixed ms", round(100*share, 6),
              *(round(1000*x, 7) for x in (odd, added, blend)))
        print("Build per slot, odd/even setup seconds, independent proof days",
              build, setup_old, setup_even, round(proof/86400, 6))
        print("Phase ns, odd/mixed CPU years, odd/mixed elapsed years, saved %,",
              "slowest-price years, saved %")
        for ns in (FAST, D(1), SLOW, D("1.8"), D(2)):
            previous = calendar(old, ns, baseline)
            current = calendar(mixed, ns, typical)
            worst = calendar(mixed, ns, upper)[0]
            assert worst >= current[0]
            print(ns, *(round(x, 3) for x in (previous[1], current[1], previous[0], current[0])),
                  round(100*(1-current[0]/previous[0]), 6), round(worst, 3),
                  round(100*(1-worst/previous[0]), 6))

        # Attribute the original cross-clock comparison in saved elapsed years.
        old_y, _, old_gpu, old_other, old_work = calendar(old, FAST, baseline)
        new_y, _, new_gpu, new_other, new_work = calendar(mixed, SLOW, typical)
        assert (old_work, new_work) == (740_175_335_542_939, 733_270_740_295_798)
        old_slots = sum(row[2] for row in old)
        fewer = old_gpu*(old_slots-sum(SLOTS))/old_slots
        shorter = old_gpu-fewer-new_work*odd/YEAR
        parity = new_work*(odd-blend)/YEAR
        wait = (old_y-old_gpu-old_other)-(new_y-new_gpu-new_other)
        parts = (fewer, shorter, parity, wait, old_other-new_other)
        assert abs(sum(parts)-(old_y-new_y)) < D("1e-24")
        worst_y = calendar(mixed, SLOW, upper)[0]
        print("Odd .8 vs mixed 1.6 ns, proxy/worst saved %, odd/mixed primary GPU years",
              round(100*(1-new_y/old_y), 6), round(100*(1-worst_y/old_y), 6),
              round(old_gpu, 3), round(new_gpu, 3))
        print("Saved years from slots, exponent, parity price, CPU wait, other",
              *(round(x, 4) for x in parts))
        print("Years removed by signed-row builds instead, odd/mixed",
              round((old_slots-318)*build/YEAR, 5), round((sum(SLOTS)-634)*build/YEAR, 5))
        margins(mixed, old_y, typical, share, odd)

        # Timing changes leave both fixed-slot probability calculations intact.
        # Mixed scores are the published nine-release exponential checks. Its
        # per-stream quotas require the full even census, not the pricing proxy.
        scenarios = ({}, {"rate": D(".99")}, {"thinning": D(".88")}, {"variance": D(200)})
        print("Odd scores nominal, .99 rate, .88 survival, double variance",
              *(round(cost.verify(original, old, **kw)[0], 8) for kw in scenarios))
        print("Published mixed scores in same order", ".500081889 .496599 .499741 .499433")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("odd_ms", type=D)
    parser.add_argument("even_ms", type=D)
    parser.add_argument("build_seconds", type=D)
    parser.add_argument("--odd-setup", type=D)
    parser.add_argument("--even-setup", type=D)
    args = parser.parse_args()
    price(**vars(args))
