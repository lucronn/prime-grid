"""Reprice the first T4 pilot or compare its fixed queue on a second T4 row."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from hashlib import sha256
from itertools import accumulate, product
from json import loads
from math import log1p
from pathlib import Path
from statistics import mean, median
from subprocess import run
from tempfile import TemporaryDirectory

from mersenne_guarded_replay import RACE
from prime_norm_window_wheel_quarticdevice import A, ARMS, STRESS_A, arm_names, expected, validate
from prime_norm_window_wheel_quarticrampcheck import measured, score
from prime_norm_window_wheel_quarticreserve import (
    CACHE, CHARGES, KEY, OPENING, allocate, calendar, fifo, q, verify,
)
from prime_norm_window_wheel_quarticswitch import reserve
from prime_norm_window_wheel_quarticwide import LENGTH, m


ATTEMPT = "b04fa00cec4d471e80f38c2d88d92fb9"
PIN = "974973be30b463ea7c1a26ce78b9023ff3ddb12cbb26bb08104573f018adfa36"
ARCHIVE = RACE/"cuda-quartic-96"
REPORT = ARCHIVE/ATTEMPT/"report.json"


def read(outer=None, confirm=False, stress=False):
    if outer is None:
        data = REPORT.read_bytes()
        assert sha256(data).hexdigest() == PIN
        report = loads(data, parse_float=D)
        assert report["hashes"] == expected() and report["attempt"] == ATTEMPT
        visits = validate(report["trial"])
        arms = ARMS
    else:
        from prime_norm_window_wheel_quartict4 import inspect_run, latest

        # Verify the assignment receipt, archived code, GMP digests and timing
        # order through the same offline path as the controller's --verify.
        folder = latest(ARCHIVE, outer, outer=True, confirm=confirm, stress=stress)
        with redirect_stdout(None):
            report, visits = inspect_run(folder, outer=True, confirm=confirm, stress=stress)
        arms = arm_names(True, confirm, stress)
        print("verified five-arm attempt", report["attempt"])
    lines = [line.split() for line in report["trial"].splitlines()]
    setup, = (D(line[1]) for line in lines if line[0] == "SETUP")
    samples = [[D(line[4])/(1000*int(line[3])) for line in lines
                if line[0] == "TIME" and int(line[2]) == i] for i in range(len(arms))]
    for i, sample in enumerate(samples):
        assert len(sample) == len(visits) == (12 if outer is None else 10)
        assert all(abs(float(t)*1000-row[i]) < 1e-10 for t, row in zip(sample, visits, strict=True))
    # Charge the entire benchmark build to each sign and multiplier and
    # construction of all benchmark tables to every attempted candidate.
    raw = 109_970_845
    base = D(2001)+D(raw)/1000+D(4**17)/4_000_000+75*86400
    build = D(str(report["build_seconds"]))
    assert build.is_finite() and build > 0
    base += D(8*raw+4*m.SHORT)/m.RATE + 318*build
    ratio = D(m.WIDE*m.additions(m.WIDE))/(m.SHORT*m.additions(m.SHORT))
    assert ratio == D(33)/28
    proof = D("1.120")+setup+(4*(q.START+LENGTH-1)-1)*mean(samples[0])*ratio
    if outer is not None:
        print("build seconds per signed row, total build days", build, 318*build/86400)
    print("setup seconds per slot, proof days", setup, proof/86400)
    return samples, base+proof, CHARGES[2]+setup


def templates(size):
    for main in range(58, 62):
        yield OPENING+[(main, size)]
        for depth, length in product(range(57, main), (4, 8, 12, 16, 24, 32, 48, 64, 96)):
            yield OPENING+[(depth, OPENING[-1][1]+length), (main, size)]


def search(counts, charges):
    prefix = [0]+list(accumulate(counts))
    depths = (52, 56, 57, 58, 59, 60, 61)
    times = {k: tuple(map(float, fifo.publication(k, 1))) for k in depths}
    hazards = {k: [0]+[-log1p(-k*float(q.EULER)/(4*q.last(i)+1)) for i in range(len(counts))]
               for k in depths}
    best = {}
    tested = 0
    for stages, util, cap in product(templates(len(counts)), (88, 90, 92, 94, 96), (12, 16, 20, 24, 32)):
        years, plan = allocate(prefix, times, hazards, stages, util, cap, charges)
        tested += 1
        deepest = max(k for k, _, _, _ in plan)
        if deepest not in best or years < best[deepest][0]:
            best[deepest] = years, plan, util, cap
    print("configurations", tested)
    for depth, (years, plan, util, cap) in sorted(best.items()):
        assert verify(counts, plan)[0] >= D(".5")
        assert abs(float(calendar(plan, 1, charges)[0])-years) < 1e-6
        print("depth, utilization, cap, releases, years", depth, util, cap, len(plan), round(years, 3))
    _, plan, util, _ = min(best.values(), key=lambda record: record[0])
    print("selected", plan)
    return plan, util


def replay(plan, charges, utilization):
    ends = [row[1] for row in plan]
    depths = [row[0] for row in plan]
    with TemporaryDirectory(prefix="quartic-phases-") as tmp:
        exe = Path(tmp)/"sieve"
        run(["cc", "-std=c11", "-Wall", "-Wextra", "-Werror", "-O3", "-DDENSE_PANEL",
             f"-DDENSE_RELEASES={len(plan)}", Path(__file__).with_name("prime_norm_window_wheel_quarticbatch.c"),
             "-o", exe], check=True)
        intervals, times = measured(ends, depths, exe, 20261220489)
    slots = []
    ratios = []
    for i, (k, end, used, quota) in enumerate(plan):
        if i == 0 or k != depths[i-1]:
            shallow = deeper = 0
        shallow += intervals[i][0]
        deeper += intervals[i][1]
        assert quota == utilization*153*shallow//(1000*k)
        slots.append((used, quota, shallow, deeper))
        ratios.append(deeper*18/(shallow*17))
    print("TF17 and TF18 total, prefix ratio range", *map(sum, zip(*intervals)), min(ratios), max(ratios))
    for level in (17, 18):
        result = score(slots, level, ends, depths)
        print("rational passes", level, result >= D(".5"))
        assert result >= D(".5")
    sizes = [(b-a)*q.BIN for a, b in zip([0]+ends, ends)]
    for ns in (.8, 1):
        fractions = [[v/(10000+ns*size) for v in sample] for sample, size in zip(times, sizes)]
        print("ns, observations, max median, max, overruns", ns, sum(map(len, fractions)),
              max(map(median, fractions)), max(map(max, fractions)),
              sum(val > 1 for row in fractions for val in row))
    primary, fixed, handoff = charges
    for reduce in (median, max):
        cpu = gpu = D(0)
        for (k, end, used, _), size, sample in zip(plan, sizes, times):
            setup, slope = fifo.publication(k, D(str(reduce(sample)))/size)
            cpu += setup+slope*(size//q.BIN)
            gpu = max(cpu, gpu)+used*(4*q.last(end-1)-1)*primary
        years = (gpu+fixed+sum(row[2] for row in plan)*handoff)/q.YEAR
        print(reduce.__name__, "CPU and calendar years", round(cpu/q.YEAR, 5), round(years, 5))


def forward(plan, ns, charges):
    # Independently accumulate service times in publication order, using
    # exact decimal arithmetic for the repeated prime count and charges.
    price, fixed, handoff = charges
    previous = 0
    cpu = gpu = D(0)
    for depth, end, slots, _ in plan:
        bound = D(2)**depth
        primes = (bound/(bound.ln()-D("1.1"))).to_integral_value(rounding="ROUND_CEILING")
        scan = D(str(ns))*4096*(end-previous)
        cpu += (5*bound+(10000+scan)*primes)/10**9
        exponent = 83048202+4096*end-1
        gpu = max(gpu, cpu)+price*slots*(4*exponent-1)
        fixed += slots*handoff
        previous = end
    return (gpu+fixed)/31557600


def frozen_plan(counts, revised=False):
    """Reconstruct both schedules without tuning on the confirmation timings."""
    if revised:
        stages = OPENING+[(59, stop) for stop in (13, 22, 33, 48, 67, 87, 102)]+[(60, 115), (60, 120)]
        last_slots, total, survivors, final_quota = 53_358+512, 2_221_353, 9_363_968, 269_122
    else:
        stages = OPENING+[(59, 14)]+[(60, stop) for stop in (26, 39, 53, 68, 84, 99, 113, 124)]
        last_slots, total, survivors, final_quota = 82_586, 2_193_248, 9_605_893, 1_952_382
    plan = []
    start = previous = offered = 0
    for depth, end in stages:
        if depth != previous:
            start = plan[-1][1] if plan else 0
            previous, offered = depth, 0
        quota = 92*153*sum(counts[start:end])//(1000*depth)
        slots = last_slots if end == stages[-1][1] else quota-offered
        assert 0 < slots <= quota-offered
        plan.append((depth, end, slots, quota))
        offered = quota
    assert sum(counts[:stages[-1][1]]) == survivors and plan[-1][-1] == final_quota
    assert sum(row[2] for row in plan) == total
    bound, loss = verify(counts, plan)
    assert bound >= D(".5")
    print("frozen slots, score, shortage", total, bound, loss)
    return plan


def releases(plan, ns):
    """CPU publication seconds and GPU square count before each release."""
    published = D(0)
    previous = done = 0
    for depth, end, slots, _ in plan:
        setup, slope = fifo.publication(depth, ns)
        published += setup+slope*(end-previous)
        yield published, done
        done += slots*(4*q.last(end-1)-1)
        previous = end


def matched(counts, samples, fixed, handoff, physical=False, confirm=False, stress=False):
    plan = frozen_plan(counts)
    revised = frozen_plan(counts, revised=True)
    prices = dict(zip(arm_names(True, confirm, stress), map(mean, samples), strict=True))
    exponent = STRESS_A if stress else A
    chosen = prices["joint"], fixed, handoff
    for name, price in prices.items():
        print(name, "ms per square, first test days", round(price*1000, 8),
              round(price*(4*exponent-1)/86400, 6))
    for ns in (.8, 1):
        arrivals = list(releases(plan, ns))
        startup = arrivals[0][0]
        # A release can interrupt a running GPU only when its publication
        # lags the initial release by more than the preceding GPU work.
        threshold = max((time-startup)/done for time, done in arrivals[1:])
        print("ns, initial CPU wait years, ms per square to hide later releases",
              ns, round(startup/q.YEAR, 6), round(1000*threshold, 8))
        base = calendar(plan, ns, (prices["positive"], fixed, handoff))[0]
        for name, price in prices.items():
            charges = price, fixed, handoff
            years, cpu, gpu, other, squares = calendar(plan, ns, charges)
            assert squares == 730_795_288_547_872
            assert abs(years-forward(plan, ns, charges)) < D("1e-24")
            delay = [time-done*price for time, done in arrivals]
            idle = max(delay)
            assert abs(years-gpu-other-idle/q.YEAR) < D("1e-24")
            print(name, "total, CPU, GPU, overhead, idle, idle after startup years",
                  *(round(x, 6) for x in
                    (years, cpu, gpu, other, idle/q.YEAR, (idle-startup)/q.YEAR)),
                  "binding release", delay.index(idle)+1,
                  "saving % vs positive, speedup", round(100*(1-years/base), 6), round(base/years, 7))
        years, cpu, gpu, other, squares = calendar(revised, ns, chosen)
        assert squares == 740_175_335_542_939
        assert abs(years-forward(revised, ns, chosen)) < D("1e-24")
        print("revised joint years, CPU, GPU, other, idle, saving %, speedup",
              *(round(x, 6) for x in
                (years, cpu, gpu, other, years-gpu-other, 100*(1-years/base), base/years)))
        for subset in (slice(1, None), slice(5), slice(5, None)):
            control = calendar(plan, ns, (mean(samples[1][subset]), fixed, handoff))[0]
            target = calendar(revised, ns, (mean(samples[4][subset]), fixed, handoff))[0]
            print("sensitivity baseline years, joint years, saving %",
                  round(control, 4), round(target, 4), round(100*(1-target/control), 5))
    for kw in ({"rate": D(".99")}, {"thinning": D(".88")}, {"variance": D(200)}):
        print(kw, "revised score", round(verify(counts, revised, **kw)[0], 9))
    if physical:
        if not confirm and not stress:
            # Reproduce the selection only on the original tuning sample.
            proposal, utilization = search(counts, chosen)
            depth, end, slots, quota = proposal[-1]
            assert utilization == 92 and proposal[:-1]+[(depth, end, slots+512, quota)] == revised
        replay(revised, chosen, 92)


def study(physical, outer=None, confirm=False, stress=False):
    samples, fixed, handoff = read(outer, confirm, stress)
    raw, counts = next((raw, c) for mode, bits, raw, c in loads(CACHE.read_text()) if (mode, bits) == KEY)
    assert raw == 109970845 and len(counts) == 256 and sum(counts) == 15993105
    if outer is not None:
        return matched(counts, samples, fixed, handoff, physical, confirm, stress)
    baseline = reserve()
    print("baseline score, shortage", *verify(counts, baseline))
    prices = list(map(mean, samples))
    print("old primary ms", 1000*CHARGES[0])
    for name, price in zip(ARMS, prices):
        charges = price, fixed, handoff
        print(name, "ms, first test days, multiple of projection",
              round(price*1000, 8), round(price*(4*A-1)/86400, 5), round(price/CHARGES[0], 6))
        for ns in (.8, 1):
            years, cpu, gpu, setup, squares = calendar(baseline, ns, charges)
            assert abs(years-forward(baseline, ns, charges)) < D("1e-24")
            assert squares == 755371655512396
            print(ns, "total, CPU, GPU, other, idle", *(round(x, 6) for x in
                                                         (years, cpu, gpu, setup, years-gpu-setup)))
    primary = prices[1], fixed, handoff
    plan, util = search(counts, primary)
    print("slots, score, shortage", sum(r[2] for r in plan), *verify(counts, plan))
    depth, end, used, quota = plan[-1]
    fewer = plan[:-1]+[(depth, end, used-1, quota)]
    assert verify(counts, fewer)[0] < D(".5")
    for kw in ({"rate": D(".99")}, {"thinning": D(".88")}, {"variance": D(200)}):
        print(kw, "conditional score", round(verify(counts, plan, **kw)[0], 9))
    for ns in (.8, 1):
        original = calendar(baseline, ns, (prices[0], fixed, handoff))[0]
        base = calendar(baseline, ns, primary)[0]
        total, cpu, gpu, other, squares = calendar(plan, ns, primary)
        assert abs(total-forward(plan, ns, primary)) < D("1e-24")
        assert total <= D(".99")*base
        print(ns, "selected total, CPU, GPU, idle, squares", *(round(x, 6) for x in
                                                             (total, cpu, gpu, total-gpu-other)), squares)
        print("saving schedule, combined %, speedup", round(100*(1-total/base), 6),
              round(100*(1-total/original), 6), round(original/total, 7))
        for method in (lambda x: x[1:], lambda x: x[:6], lambda x: x[6:]):
            neg, pos = [mean(method(series)) for series in samples[:2]]
            ref = calendar(baseline, ns, (neg, fixed, handoff))[0]
            target = calendar(plan, ns, (pos, fixed, handoff))[0]
            print("sensitivity reference, selected, saving %", round(ref, 4), round(target, 4),
                  round(100*(1-target/ref), 5))
    if physical:
        replay(plan, primary, util)


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--physical", action="store_true")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--outer", metavar="ATTEMPT", help="price a verified eight-step report")
    mode.add_argument("--confirm", metavar="ATTEMPT", help="price a verified sixteen-step report")
    mode.add_argument("--stress", metavar="ATTEMPT", help="price a verified high-multiplier report")
    args = parser.parse_args()
    with localcontext() as context:
        context.prec = 44
        study(args.physical, args.outer or args.confirm or args.stress,
              confirm=args.confirm is not None, stress=args.stress is not None)
