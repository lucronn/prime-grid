"""Verify the paired T4 screen runs against independent parity-grid arithmetic."""

from collections import defaultdict
from decimal import Decimal as D, localcontext
from functools import cache
import re

from flint import fmpz

import gfn_discovery_grid_reference as reference
from gfn_discovery_parity_grid import SIZE


KERNELS = (("gate", 256, 17412), ("direct", 320, 32340), ("cached", 320, 32340))
CONTROL_BITS = (41, *range(71, 84))
WIDTH = 1 << 22


def duration(value):
    if not re.fullmatch(r"[0-9]+\.[0-9]{9}", value) or D(value) <= 0:
        raise ValueError(f"Invalid grid duration {value!r}")
    return D(value)


def resources(lines):
    if next(lines, None) != "DEVICE Tesla T4 7.5":
        raise ValueError("Expected a Tesla T4")
    active_blocks = []
    local_bytes = []
    for kernel, threads, shared in KERNELS:
        row = next(lines, "").split()
        if len(row) != 7 or row[:3] != ["KERNEL", kernel, str(threads)]:
            raise ValueError(f"Missing kernel report for {kernel}")
        regs, local, memory, active = map(int, row[3:])
        if not (0 < regs <= 255 and local >= 0 and shared <= memory < shared+128):
            raise ValueError(f"Invalid {kernel} kernel resources")
        registers = threads*((regs+7)//8*8)
        if not 0 < active <= min(1024//threads, 65536//memory, 65536//registers):
            raise ValueError(f"Impossible {kernel} occupancy")
        active_blocks.append(active)
        local_bytes.append(local)
    print("Gate/direct/cached active blocks, all >=2, local bytes", active_blocks,
          min(active_blocks) >= 2, local_bytes)


@cache
def control(bits):
    """Reconstruct every small pass set, true or planted hit list, and key digest."""
    start = 1 << (bits-23)
    masked, passing = reference.gate(start, reference.WIDTH)
    k = next(i for i in range(start, start+reference.WIDTH)
             if fmpz(1+reference.STEP*i).is_prime())
    if k not in passing:
        raise ValueError(f"First prime absent from {bits}-bit reference gate")
    if bits == 41:
        hits, hit_hash = reference.transfer()
        multiplier = 1
    else:
        hits = 2
        hit_hash = reference.fold((k, 0, 0, k, 1, 0))
        multiplier = 5
    keys = reference.keys(k, multiplier)
    mask = (1 << 29)-1
    key_hash = reference.fold((key >> shift) & mask for key in keys for shift in (0, 29, 58))
    return masked, len(passing), hits, reference.fold(passing), hit_hash, key_hash


@cache
def first_window(start):
    masked, passing = reference.gate(start, WIDTH)
    return masked, len(passing), reference.fold(passing)


def group(lines, bits, start, length, arms):
    """Compare all reported counters and hashes for a pair or an ABBA group."""
    expected = None
    times = ([], [])
    for arm in arms:
        row = next(lines, "").split()
        if len(row) != 13 or row[:5] != ["TRIAL", str(bits), str(start), str(length), str(arm)]:
            raise ValueError(f"Expected {bits}-bit window at {start}, arm {arm}")
        if not all(re.fullmatch(r"[0-9a-f]{16}", h) for h in row[9:12]):
            raise ValueError(f"Bad fingerprint at {start}")
        masked, passed, checks, hits = map(int, row[5:9])
        pass_hash, hit_hash, key_hash = (int(h, 16) for h in row[9:12])
        if not (0 < passed <= masked <= length and 0 <= hits <= checks <= passed*SIZE**2):
            raise ValueError(f"Invalid screen counters at {start}")
        result = masked, passed, checks, hits, pass_hash, hit_hash, key_hash
        if expected is not None and result != expected:
            raise ValueError(f"Different screen results at {start}")
        expected = result
        times[arm].append(duration(row[12]))

    if length == reference.WIDTH:
        if (masked, passed, hits, pass_hash, hit_hash, key_hash) != control(bits):
            raise ValueError(f"Independent {bits}-bit audit failed")
        if bits != 41 and checks < 3:
            raise ValueError(f"Missing bad-tag control at {start}")
    elif hits or hit_hash or key_hash:
        raise ValueError(f"Unexpected synthetic hit or key record at {start}")
    return expected, times


def verify(report, run):
    """Verify a report returned by gfn_t4.inspect_run and score its 16 matched windows."""
    from gfn_discovery_grid_t4 import windows

    if not __debug__:
        raise RuntimeError("Enable the grid reference checks")
    if run not in (0, 1) or report.get("trial_stderr"):
        raise ValueError("Invalid grid run or unexpected stderr")
    lines = iter(report["trial"].splitlines())
    resources(lines)
    label, value = next(lines, "").split()
    if label != "SETUP":
        raise ValueError("Missing grid setup")
    setup = duration(value)
    elapsed = setup
    for bits in CONTROL_BITS:
        outcome, times = group(lines, bits, 1 << (bits-23), reference.WIDTH, (0, 1))
        elapsed += times[0][0]+times[1][0]
        if bits == 41:
            print("Transfer masked, passed, checks, hits, hit hash", *outcome[:4], f"{outcome[5]:016x}")

    _, times = group(lines, 81, 3 << 57, WIDTH, (0, 1))
    warm = times[0][0], times[1][0]
    elapsed += sum(warm)
    schedule = list(windows(run))
    if len(schedule) != 16 or len({start for _, start, _ in schedule}) != 16:
        raise ValueError("Expected 16 distinct scored windows")
    totals = defaultdict(lambda: [D(0), D(0)])
    wins = 0
    peaks = [D(0), D(0)]
    counts = [0]*4
    for index, (bits, start, first) in enumerate(schedule):
        outcome, times = group(lines, bits, start, WIDTH, (first, 1-first, 1-first, first))
        if index == 0 and (outcome[0], outcome[1], outcome[4]) != first_window(start):
            raise ValueError("Independent full-window gate mismatch")
        counts = [a+b for a, b in zip(counts, outcome[:4], strict=True)]
        wins += sum(b < a for a, b in zip(*times, strict=True))
        for arm, repeats in enumerate(times):
            total = sum(repeats)
            elapsed += total
            peaks[arm] = max(peaks[arm], *repeats)
            for key in ("all", f"width{bits}", f"half{index//8}"):
                totals[key][arm] += total

    label, value = next(lines, "").split()
    trial = D(str(report["trial_seconds"]))
    if label != "WALL" or not trial.is_finite() or not elapsed <= duration(value) <= trial:
        raise ValueError("Inconsistent grid wall time")
    if next(lines, None) != "PASS GRID" or next(lines, None) is not None:
        raise ValueError("Incomplete or trailing grid records")

    ratios = {key: after/before for key, (before, after) in totals.items()}
    ratio = ratios["all"]
    worst_width = max((key for key in totals if key.startswith("width")), key=ratios.get)
    worst_half = max(("half0", "half1"), key=ratios.get)
    passed = ratio < D(".95") and ratios[worst_half] < 1
    inclusive = tuple(max(a, b) for a, b in zip(peaks, warm, strict=True))
    print("Scored distinct positions, masked, passed, checks, hits", WIDTH*len(schedule), *counts)
    print("Setup, scored peaks, peaks including warmup (seconds)", setup, *peaks, *inclusive)
    print("Direct/cached seconds, fraction saved, paired wins of 32, pass",
          *totals["all"], round(1-ratio, 9), wins, passed)
    print("Worst width and half, cached/direct", worst_width, round(ratios[worst_width], 9),
          worst_half, round(ratios[worst_half], 9))
    return dict(setup=setup, peaks=tuple(peaks), inclusive=inclusive, totals=tuple(totals["all"]),
                ratio=ratio, passed=passed)


def compare():
    """Replay both archived runs, then match or exceed the previously achieved scores."""
    from gfn_discovery_grid_t4 import configuration, replay, windows
    import gfn_discovery_parity_tariff as tariff

    attempts = ("bfad31d1a02347529b1d222d361ffac6", "1f80d23fc3f94928b25c37ed11b4288f")
    assert len({k for r in range(2) for _, k, _ in windows(r)}) == 32
    runs = [replay(configuration(r), attempt, r) for r, attempt in enumerate(attempts)]
    direct, cached = [sum(row["totals"][i] for row in runs) for i in range(2)]
    setup = max(row["setup"] for row in runs)
    peaks = [max(row["peaks"][i] for row in runs) for i in range(2)]
    inclusive = [max(row["inclusive"][i] for row in runs) for i in range(2)]
    print("Combined direct, cached, percent saved, speedup", direct, cached,
          round(100*(1-cached/direct), 8), round(direct/cached, 9))
    print("Maximum setup, direct, cached, warm-inclusive peaks", setup, *peaks, *inclusive)
    panels = tariff.schedules()
    legacy = tariff.blocks.depth.GRID.FEE*tariff.blocks.depth.SCALE/tariff.MARGIN
    passed = all(row["passed"] for row in runs)
    for density, panel in panels.items():
        old = panel["17/16"]
        previous = old.costs(legacy, D(0))
        print("Density, previous, stress, slow, both", density, *(round(x, 6) for x in previous))
        assert round(previous[0], 6) == tariff.CURRENT[density]
        best = {}
        for rate, label in zip([*peaks, *inclusive], ("direct", "cached", "warm-direct", "warm-cached"),
                               strict=True):
            costs = {key: plan.costs(rate, setup, True) for key, plan in panel.items()}
            winner = min(tariff.SCALES, key=lambda key: costs[key][0])
            best[label] = winner, costs[winner]
            print("Rate, winner, years, old depth, diagnostic limit", label, winner,
                  *(round(costs[k][0], 6) for k in (winner, "17/16", "limit")))
        key, prices = best["cached"]
        plan = panel[key]
        assert plan.score >= old.score
        prior = tariff.blocks.delivery(plan.jobs-1, density, plan.windows)[0]
        print("Windows, depth, jobs, grants, fewer jobs", plan.windows,
              round(tariff.blocks.depth.depth(plan.windows), 10), plan.jobs, plan.grants,
              old.jobs-plan.jobs)
        print("Prior, target, score", *(round(s, 15) for s in (prior, old.score, plan.score)))
        print("Cached primary and stresses", *(round(p, 6) for p in prices))
        if density == 1:
            print("Fixed count .99 and .95", *(round(tariff.blocks.delivery(plan.jobs, d, plan.windows)[0], 12)
                  for d in (D(".99"), D(".95"))))
        for comparison, reference in (("previous", previous),
                                      ("cached old depth", old.costs(peaks[1], setup, True)),
                                      ("direct same depth", plan.costs(peaks[0], setup, True)),
                                      ("direct best", best["direct"][1])):
            savings = [a-b for a, b in zip(reference, prices, strict=True)]
            print("Savings vs", comparison, *(round(v, 6) for v in savings),
                  "percent, speedup", round(100*savings[0]/reference[0], 7),
                  round(reference[0]/prices[0], 9))
        print("Warm peak at selected depth", round(plan.costs(inclusive[1], setup, True)[0], 6))
        if density >= D(".99"):
            passed &= prices[0] <= previous[0]*D(".999") and prices[3] < previous[3]
            passed &= prices[0] < best["direct"][1][0]
    print("Device and matched price criteria", passed)
    return passed


if __name__ == "__main__":
    with localcontext() as context:
        context.prec = 60
        if not compare():
            raise SystemExit("Matched price test failed")
