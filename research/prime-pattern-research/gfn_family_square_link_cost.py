"""Audit the two 116-cut screen endpoints and price their linked native paths.

Use the compiled directory and the public 40-bit live mask. All rates
inferred from instruction counts are sensitivity cases, never GPU timings.
"""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from pathlib import Path
import re

from flint import ctx

from gfn_family_square_dispatch_check import field_plan
from gfn_family_square_frontier import RAW, REFERENCE, SETUP, YEAR, Point, square
from gfn_family_square_host_price import stressed
from gfn_family_square_link import endpoints, script, stage
from gfn_family_square_wave_host import sensitivity
from gfn_fourth_link_cost import (
    BASE, LENGTH, MIDDLE, cases, interval, native, opcode, profile, tally, target, total, visit,
)


RATIO = F("1.5432639")
INDEX_DIGEST = "80ef91504f0d371bc944eddbeb7b9ec7da950e99b3bf76d801ef96a93758e5d8"


def screen_resources(folder, code):
    log = (folder/"compiler.txt").read_text()
    report = (folder/"resource.txt").read_text()
    source = (folder/"square.cu").read_text()
    assert "__launch_bounds__(Threads,2) screen(" in source
    assert "static_assert(sizeof(Table)==31928)" in source
    sizes = {}
    for name, body in code.items():
        threads = int(re.match(r"_ZN11square_wave6screenILj(\d+)E", name)[1])
        assert f"template __global__ void screen<{threads}>" in source
        row = re.search(rf"Function {name}:\s+REG:(\d+) STACK:0 SHARED:31928 LOCAL:0\b", report)
        registers = int(row[1])
        entry, = [s for s in log.split("Compiling entry function '") if s.startswith(name+"' for 'sm_75'")]
        assert "0 bytes stack frame, 0 bytes spill stores, 0 bytes spill loads" in entry
        assert f"Used {registers} registers, used 1 barriers, 31928 bytes smem" in entry
        assert 2*threads <= 1024 and 2*threads*((registers+7)//8*8) <= 65536
        assert 2*((31928+255)//256*256) <= 65536
        assert body.count("BAR.SYNC 0x0") == 10
        sizes[threads] = registers, len(body)
    assert sizes == {256: (64, 3088), 320: (66, 3112), 384: (66, 3112)}
    print("Screen threads to registers and padded words", sizes)


def selector(body, primes, indexed):
    """Trace the warp-uniform decision to blockIdx.y or the first word of its bank."""
    if indexed:
        assert body[6] == "S2UR UR18, SR_CTAID.Y"
        assert [s for s in body[7:790] if "UR18" in s] == [
            "IMAD R75, R0, R75, UR18", "UIMAD.WIDE UR4, UR18, UR6, UR4"]
        assert body[790] == "UISETP.GT.AND UP1, UPT, UR18, 0x2, UPT"
        assert all("UP1" not in line for line in body[791:793])
        assert body[793] == "PLOP3.LUT P0, PT, PT, PT, UP1, 0x80, 0x0"
        assert all("P0" not in line for line in body[794:807])
        assert body[807] == "@P0 BRA 0x3830"
        return 807, [y > 2 for y in range(11)]
    assert body[2] == f"UMOV UR10, {hex(4_404_096)}"
    assert body[4] == "S2UR UR9, SR_CTAID.Y"
    assert not any(re.search(r"\bUR(9|10)\b", s) for s in body[5:28])
    assert body[26] == "ULDC.64 UR6, c[0x0][0x168]"
    assert body[28] == "UIMAD.WIDE UR6, UR9, UR10, UR6"
    assert all(not re.search(r"\bUR[67]\b", body[pc]) for pc in (27, 29, 30, 31))
    assert body[32] == "LDG.E.CONSTANT.SYS R61, [UR6]"
    writes = r"^(?:@!?P\d+ )?(?:\S+ R61,|\S*(?:WIDE|64)\S* R60,)"
    assert not any(re.match(writes, line) for line in body[33:784])
    assert body[773] == f"ISETP.NE.AND P0, PT, R61, {hex(primes[1])}, PT"
    assert body[782] == f"ISETP.NE.AND P2, PT, R61, {hex(primes[2])}, PT"
    assert body[783] == f"ISETP.NE.AND P0, PT, R61, {hex(primes[0])}, P0"
    assert all("P0" not in line for line in body[774:783])
    assert all(not re.search(r"\bP[02]\b", line) for line in body[784:804])
    assert body[804] == "@P0 BRA P2, 0x37e0"
    return 804, [q != primes[1] and q != primes[0] and q != primes[2] for q in primes]


def middle(body, timing, primes, indexed):
    branch, ordinary = selector(body, primes, indexed)
    assert ordinary == [False]*3+[True]*8
    end, = [i for i, s in enumerate(body) if opcode(s) == "EXIT"]
    assert body[end] == "EXIT" and body[end+1] == f"BRA {hex(16*(end+1))}"
    assert [i for i, s in enumerate(body[:end]) if opcode(s).startswith("BRA")] == [branch]
    finish = target(body[branch])
    assert (finish, end) == ((899, 1385) if indexed else (894, 1412))
    corrected = tally(visit(body, 0, end, []) + [end], timing)
    plain = tally(visit(body, 0, end, [branch]) + [end], timing)
    skipped = tally(range(branch+1, finish), timing)
    assert skipped == tuple(c-p for c, p in zip(corrected, plain, strict=True))
    if indexed:
        assert skipped == (91, 237, 1)
    print("Middle corrected and ordinary per warp", corrected, plain)
    assert MIDDLE == 11*512*8
    weighted = total((12_288, corrected), (32_768, plain))
    # Recount control words per field without the branch traversal or tally.
    direct = [0, 0, 0]
    for skip in ordinary:
        words = timing[:end+1]
        if skip:
            words = words[:branch+1]+words[finish:]
        direct[0] += len(words)
        direct[1] += sum(delay for delay, _ in words)
        direct[2] += sum(bool(wait) for _, wait in words)
    assert tuple(n*512*8 for n in direct) == weighted
    return weighted


def costs(root, mask):
    stage(root, mask)
    native(root/"screen", screen_count=3, check_screen=screen_resources)
    base, _ = profile(root/"base")
    intervals = list(cases())
    plans = endpoints(mask)
    for label, p in plans.items():
        bits = script(p)
        for i in (28, 28+LENGTH):
            segment = bits[i:i+LENGTH]
            intervals.append((label, segment[:-1].count("1"), 1+2*int(segment[-1])))
    assert len(intervals) == 12
    assert all(interval(base, n, last) == BASE for _, n, last in intervals)
    scenarios = {}
    for label, p in plans.items():
        by_method = {}
        for indexed in (False, True):
            name = label+"_index" if indexed else label
            folder = root/name
            radix, primes, corrected = field_plan(folder)
            assert radix == p.radix and primes == tuple(q for q, *_ in p.fields) and corrected == 3
            layout = (folder/"gfn_pair_transform.cuh").read_text()
            assert "static_assert(sizeof(Bank)==4404096)" in layout
            assert "const S q = table->first[0].value;" in layout

            def compute(body, timing):
                return middle(body, timing, primes, indexed)

            data, digest = profile(folder, middle_cost=compute)
            assert (digest == INDEX_DIGEST) == indexed
            by_method[indexed] = data
            values = [interval(data, n, last) for _, n, last in intervals]
            # Each component is affine in n at a fixed final factor.
            for j, metric in enumerate(("visits", "spacing", "waits")):
                ratios = [F(v[j], BASE[j]) for v in values]
                assert min(ratios) == min(ratios[:4]) and max(ratios) == max(ratios[:4])
                print(name, metric, "min/max %", *(float(100*(r-1)) for r in (min(ratios),max(ratios))))
                if j < 2:
                    scenarios[name+" "+metric+" min"] = min(ratios)
                    scenarios[name+" "+metric+" max"] = max(ratios)
            print(name, "distinct intervals", sorted(set(values)))
        assert all(by_method[True][k] == cost for k, cost in by_method[False].items() if k != "middle")
        for _, n, last in intervals:
            before = interval(by_method[False], n, last)
            after = interval(by_method[True], n, last)
            assert all(i < q for i, q in zip(after, before, strict=True))
    return scenarios


def upper_bill(groups, jobs, rate):
    """Compute a weighted order statistic, then charge all excesses over it."""
    fees = [(a + b*rate, size) for a, b, size in groups]
    candidates = sorted(set(v for v, _ in fees))
    lo, hi = 0, len(candidates)
    while lo+1 < hi:
        mid = (lo+hi)//2
        if sum(n for v, n in fees if v >= candidates[mid]) >= jobs:
            lo = mid
        else:
            hi = mid
    t = candidates[lo]
    assert sum(n for v, n in fees if v > t) < jobs <= sum(n for v, n in fees if v >= t)
    return t*jobs+sum(n*(v-t) for v, n in fees if v > t)


def free_prefix(scenarios, groups, jobs, fixed, late, tie):
    """Remove every encoded issue unit between the indexed branch and target."""
    warps = LENGTH*12_288
    for label in ("low_index", "high_index"):
        # Use the least costly final multiplier in each case.
        ratio = scenarios[label+" spacing min"] - F(warps*237, BASE[1])
        rate = square.RATE*ratio
        bill = (fixed+late+upper_bill(groups, jobs, rate))/YEAR
        gap = (ratio-tie/square.RATE)*BASE[1]/(LENGTH*MIDDLE)
        assert bill > REFERENCE and gap > 0
        print(label, "free prefix spacing %, years, extra common units needed per warp",
              float(100*(ratio-1)), float(bill), float(gap))


def price_check(scenarios):
    with redirect_stdout(None):
        rows, columns = square.geometry()
        low, high, terminal = square.proof(rows, columns)
        classes, bottom, top = square.census(rows, columns, low, high)
        fees = square.overheads({2: (bottom-square.N+1, top-square.N+1, square.N-1)}, terminal)
    groups = square.coefficients(classes)
    w = (1 << 38) - (1 << 26)
    late = w*F(25, 16)*RAW*RATIO + (w//64)*SETUP
    assert YEAR == 31_557_600_000
    for density, shortage in ((D(1), 5), (D(".99"), 8)):
        plan = square.crossing(density, 1 << 38, D(shortage))
        fixed, _ = square.charges(plan, fees)
        point = Point(D(83), plan, F(0))
        assert point.late == w
        tie = square.threshold(groups, plan.jobs, YEAR*REFERENCE-late-fixed)
        print("Yield, mixed break-even ms and %", density, float(tie), float(100*(tie/square.RATE-1)))
        if density == 1:
            free_prefix(scenarios, groups, plan.jobs, fixed, late, tie)
        trials = {"reference": square.RATE, "tie": tie}
        for name, ratio in scenarios.items():
            if density == 1 or "_index" in name:
                trials[name] = square.RATE*ratio
        for name, rate in trials.items():
            cost = (upper_bill(groups, plan.jobs, rate) + late + fixed)/YEAR
            assert cost == stressed(point, RAW*RATIO, groups, fees, rate)
            if name == "tie":
                assert cost == REFERENCE
            if name == "reference" or "_index" in name:
                no_screen = cost - w*F(25, 16)*RAW*RATIO/YEAR
                print("Checked", name, "years and free raw screen", float(cost), float(no_screen))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable native assertions")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("root", type=Path)
    cli.add_argument("mask", type=Path)
    args = cli.parse_args()
    scenarios = costs(args.root.resolve(), args.mask.resolve())
    with localcontext() as context, ctx.workprec(224):
        context.prec = 60
        sensitivity(RATIO, mixed_scenarios=scenarios)
        price_check(scenarios)
