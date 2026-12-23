"""Replay column/upper warp loads, one-poll totals and synchronization sensitivity."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from pathlib import Path
from sys import argv

from flint import ctx

from gfn_family_column import MAPPED_TABLE
from gfn_family_distinct import CAPACITIES, PLANS
from gfn_family_ordinal_link import rows
from gfn_family_square_dispatch_check import field_plan
from gfn_family_square_frontier import RAW, REFERENCE, SETUP, YEAR, Point, square
from gfn_family_square_host_price import stressed
from gfn_family_square_link_cost import INDEX_DIGEST, RATIO, middle, upper_bill
from gfn_family_square_slots import audit
from gfn_family_square_slots_check import check_costs
from gfn_fourth_link_cost import BASE, LENGTH, MIDDLE, interval, native, paths, preload, profile, tally


PLAIN = 8*4096
RESIDENT = LENGTH-1


def preload_saved(body, clock, base, banks):
    if base:
        # The only parts charged per live bank in ordinal_native.resident.
        # Each preload warp sees all lanes' paths up to reconvergence.
        ranges = [(10, 18, 22), (2, 33, 42), (9, 22, 25), (8, 25, 33)]
        path = [pc for count, start, stop in ranges for pc in range(start, stop)
                for _ in range(count)]
        return tuple((78-banks)*x for x in tally(path, clock))
    old, new = preload(body, clock, 78), preload(body, clock, banks)
    return tuple(x-y for x,y in zip(old,new,strict=True))


def workload(folder):
    """Extract just the variable paths from the older linked binaries."""
    label = folder.name
    with redirect_stdout(None):
        if label == "base":
            costs, _ = profile(folder)
        else:
            _, primes, number = field_plan(folder)
            assert number == 3
            costs, digest = profile(folder, middle_cost=lambda b,t: middle(b,t,primes,True))
            assert digest == INDEX_DIGEST
        code, times, _, (_,active) = native(folder)
    assert active == 78 and costs["resident1"] == costs["resident3"]
    factors = []
    for name, body in code.items():
        if "pipeline" not in name:
            continue
        routes, _ = paths(body)
        clock = times[name]
        work = {key:tally(steps,clock) for key, steps in routes.items()}
        saved = {size: preload_saved(body,clock,label == "base",size) for size in (68,72)}
        assert all(3*x == 5*y > 0 for x,y in zip(saved[68],saved[72],strict=True))
        factors.append((work,saved))
    assert len(factors) == 2 and factors[0] == factors[1]
    work, saved = factors[0]
    print(label, "resident F I C, preload saving", work["F"], work["I"], work["C"], saved)
    return costs, work, saved


def peaks(epochs, standard, ordinary, metric, extra=0):
    """Check the most expensive block by epoch and the best unconstrained pairing."""
    def block(word):
        tile = word >> 24
        action = word & 3
        field = word >> 4 & 15
        if tile == 0:
            carry = standard["seed"][metric] + 15*standard["skip"][metric]
        else:
            carry = 16*standard["idleC" if tile == 255 else "C"][metric]
        table = standard if field < 3 else ordinary
        col = table[("idleI","F","I")[action]][metric]
        return 16*(col + (extra if action else 0)), carry

    total = highest = floor = 0
    misses = []
    for i, epoch in enumerate(epochs):
        pairs = [block(w) for w in epoch]
        cols, carries = zip(*pairs, strict=True)
        most = max(x+y for x,y in pairs)
        ideal = max(x+y for x,y in zip(sorted(cols),sorted(carries,reverse=True),strict=True))
        assert ideal <= most
        if most > ideal:
            misses.append(i)
        highest += most
        floor += ideal
        total += sum(cols)+sum(carries)
    assert 40*highest >= total
    return total, highest, floor, misses


def charges():
    with redirect_stdout(None):
        grid, columns = square.geometry()
        low, high, terminal = square.proof(grid,columns)
        classes, bottom, top = square.census(grid,columns,low,high)
        fees = square.overheads({2:(bottom-square.N+1, top-square.N+1, square.N-1)},terminal)
        groups = square.coefficients(classes)
        plan = square.crossing(D(1),1<<38,D(5))
        fixed, _ = square.charges(plan,fees)
    point = Point(D(83),plan,F(0))
    assert (plan.jobs, plan.grants) == (1_576_360, 3_140_207)
    assert point.late % 64 == 0
    late = (point.late*F(25,16)*RAW*RATIO + (point.late//64)*SETUP)
    tie = square.threshold(groups,plan.jobs,REFERENCE*YEAR-fixed-late)

    def price(ratio):
        rate = ratio*square.RATE
        years = stressed(point,RAW*RATIO,groups,fees,rate)
        assert years == (fixed+late+upper_bill(groups,plan.jobs,rate))/YEAR
        return years

    assert price(tie/square.RATE) == REFERENCE
    return tie/square.RATE, price, plan.jobs*min(steps for _,steps,_ in groups)


def incumbent_steps():
    """Bracket the mixed rate exposure of any distinct incumbent primary list."""
    classes = [(b-2*s, n) for b, counts in CAPACITIES.items()
               for s,n in zip(square.menu.SHIFTS,counts,strict=True)]
    bounds = []
    for descending in (False, True):
        left = PLANS[D(1)].jobs
        steps = 0
        for spans, count in sorted(classes, reverse=descending):
            take = min(count, left)
            steps += take*spans*square.M
            left -= take
        assert left == 0
        bounds.append(steps)
    return bounds


def compare(price, tie, min_steps, base, trial, base_idle, trial_idle, saving, better_idle):
    """Anchor all rate changes to the historical B workload, including B's own."""
    r0 = F(trial,base)
    r1 = F(trial+trial_idle,base+base_idle)
    print("Trial prices at lambda 0 and 1",float(price(r0)),float(price(r1)))
    if r0 > tie >= r1:
        crossing = (trial-tie*base)/(tie*base_idle-trial_idle)
        assert 0 < crossing <= 1
        assert (trial+crossing*trial_idle)/(base+crossing*base_idle) == tie
        print("Lambda to tie original",float(crossing))
    # Reassign B too. The old maximum over lists moves between two
    # lines, given the smallest and largest mixed counts across lists.
    assert better_idle <= base_idle
    for steps in incumbent_steps():
        # Differentiate the two ratios. The denominator squared and
        # per-step rate are common to all supporting lines.
        slope = trial_idle*base-trial*base_idle
        assert slope < 0
        assert min_steps*slope + steps*((base_idle-better_idle)*base-saving*base_idle) < 0

        def gap(weight):
            ref = base+weight*base_idle
            delta = (saving+weight*(base_idle-better_idle))/ref
            revised = REFERENCE-delta*square.RATE*steps/YEAR
            return price((trial+weight*trial_idle)/ref)-revised

        start, end = gap(F(0)), gap(F(1))
        crossing = None
        if start > 0 >= end:
            # After clearing the common denominator each list gives an
            # affine function. Try its exact crossing, and check the
            # maximizing list afresh in case the ordering changed.
            candidate = start*base/(start*base-end*(base+base_idle))
            if gap(candidate) == 0:
                crossing = float(candidate)
            else:
                lo, hi = F(0), F(1)
                for _ in range(22):
                    mid = (lo+hi)/2
                    if gap(mid) > 0:
                        lo = mid
                    else:
                        hi = mid
                assert gap(lo) > 0 >= gap(hi)
                crossing = float(hi)
        print("Matched B steps, gaps at 0 and 1, crossing", steps, float(start),float(end),crossing)


def audit_cost(root):
    new, balanced = audit(root), audit(root,True)
    table = (root/"base"/MAPPED_TABLE).read_text()
    old = list(zip(*(r[:142] for r in rows(table)),strict=True))
    assert len(old) == len(new) == 142
    benchmark, b, savings_b = workload(root/"base")
    tie, price, min_steps = charges()
    print("Rate ratio to tie", float(tie))
    for label in ("low_index","high_index"):
        assert (root/label/MAPPED_TABLE).read_text() == table
        costs, d, saved = workload(root/label)
        check_costs(label,d,b)
        for k, kind in enumerate(("visits","spacing","waits")):
            total_b, peak_b, best_b, _ = peaks(old,b,b,k)
            for size, layout in ((68,new),(72,balanced)):
                total, peak, ideal, lost = peaks(layout,b,b,k)
                assert total == total_b and ideal == best_b
                print("B",size,kind,"original, peak, ideal, misses",peak_b,peak,ideal,len(lost))
            total_d, peak_d, _, _ = peaks(old,d,d,k)
            raw_total, raw_peak, _, _ = peaks(new,d,d,k)
            assert raw_total == total_d
            fixed_total, fixed_peak, _, _ = peaks(old,d,b,k)
            mixed_total, mixed_peak, best, misses = peaks(new,d,b,k)
            assert mixed_total == fixed_total
            t72, p72, f72, misses72 = peaks(balanced,d,b,k)
            assert (t72,p72,f72,misses72) == (mixed_total,best,best,[])
            assert len(misses) == (12 if k == 2 else 0)
            difference = sum(d[key][k]-b[key][k] for key in ("F","I"))
            exterior = sum(costs[key][k]-benchmark[key][k] for key in ("F","I"))
            assert total_d-mixed_total == PLAIN*difference
            print(label, kind, "peak B, D, unmixed new, hybrid old/new, floor, misses",
                  peak_b, peak_d, raw_peak, fixed_peak, mixed_peak, best, len(misses))
            print("Variable total B/D/hybrid", total_b,total_d,mixed_total)
            assert all(interval(benchmark,n,last) == BASE
                       for n in (0,RESIDENT) for last in (1,3))
            totals = sorted({interval(costs,n,last)[k] for n in (0,RESIDENT) for last in (1,3)})
            removed = PLAIN*(difference*RESIDENT+exterior)
            simple = [F(t-removed, BASE[k]) for t in totals]
            print("Free splice vs B, %", *(float(100*(x-1)) for x in simple))
            if k == 2:
                continue
            print("Free splice conditional years", *(float(price(x)) for x in simple))
            if k == 1:
                gap = (simple[0]-tie)*BASE[k]/(RESIDENT*PLAIN)
                full = simple[0] - F(12_288*LENGTH*237,BASE[k])
                assert gap>0 and full<tie
                print("More per ordinary warp pair, free corrections ratio and charge",
                      float(gap),float(full),float(price(full)))

            # Charge the more expensive exit and full cost of each selector.
            b_idle = (40*peak_b-total_b)*RESIDENT
            better_idle = (40*best_b-total_b)*RESIDENT
            for size, layout in ((68,new),(72,balanced)):
                for extra in ((0,) if k == 0 else (0,4,8,16)):
                    t, peak, ideal, lost = peaks(layout,d,b,k,extra)
                    assert t-mixed_total == 2*MIDDLE*extra and peak == ideal and not lost
                    trial = max(totals)-removed + (t-mixed_total-saved[size][k])*RESIDENT
                    d_idle = (40*peak-t)*RESIDENT
                    print("Banks, extra",size,extra)
                    compare(price,tie,min_steps,BASE[k],trial,b_idle,d_idle,
                            savings_b[68][k]*RESIDENT,better_idle)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all checks")
    with localcontext() as precision, ctx.workprec(224):
        precision.prec = 60
        audit_cost(Path(argv[1]))
