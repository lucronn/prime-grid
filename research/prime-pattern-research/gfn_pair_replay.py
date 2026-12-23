"""Verify the signed GFN transition receipts and compare both engines offline."""

from argparse import ArgumentParser
from contextlib import redirect_stderr, redirect_stdout
from dataclasses import dataclass
from decimal import Decimal as D, localcontext
from hashlib import sha256
import json
import re

import gfn_dither_columns_receipt as pilot
from gfn_dither_columns_replay import raw, savings
from gfn_symmetric_budget import MIXED, PLAIN
import gfn_t4


MANIFESTS = {
    "high": "b9819758ea7092654fe40f7cacdb4c71e06282c6938d44ce8caa45aac10a96ea",
    "low": "9e533aa8d9ff0a6c91c7ece4b327e2f15a21e6fee2ff06fb3151a8335396bd7e",
}
# Threads, shared KiB, and the kernel name fragment in NVCC's PTXAS output.
KERNELS = (
    (512, 32, "14pair_transform6detail7columnsILb0E"),
    (512, 32, "14pair_transform6detail7columnsILb1E"),
    (256, 16, "14pair_transform6detail6middleE"),
    (256, 15, "10pair_carry5carryILb1ELi1E"),
    (256, 15, "10pair_carry5carryILb1ELi3E"),
)

Pair = tuple[D, D]
Row = tuple[Pair, Pair, int, int]


@dataclass
class Result:
    """Mixed then plain. Each timing pair is (original, signed) in ms."""

    passed: bool
    rows: list[list[Row]]
    prices: Pair  # Calibrated seconds per step
    times: list[Pair]  # Arithmetic, actual draw and refresh, last publication
    draws: list[Pair]
    peak_draw: D
    peak_export: D
    local: tuple[int, ...]


def resources(lines, log):
    local_bytes = []
    spills = {}
    pattern = (r"Function properties for _ZN(\w+)\s*\n"
               r"\s*\d+ bytes stack frame, (\d+) bytes spill stores, (\d+) bytes spill loads")
    for name, stores, loads in re.findall(pattern, log):
        spills[name] = int(stores), int(loads)
    spill_free = True
    for index, (line, kernel) in enumerate(zip(lines, KERNELS, strict=True)):
        threads, kib, name = kernel
        tag, number, regs, local, shared, active = line.split()
        if (tag, number) != ("KERNEL", str(index)):
            raise ValueError(f"expected kernel {index}")
        regs, local, shared, active = map(int, (regs, local, shared, active))
        if not 0 < regs <= 255 or local < 0 or shared != kib*1024:
            raise ValueError(f"invalid resources for kernel {index}")
        # Turing allocates registers in units of 256 per warp.
        per_block = threads * ((regs+7)//8 * 8)
        limit = min(1024//threads, 65536//shared, 65536//per_block)
        if not 0 < active <= limit:
            raise ValueError(f"impossible occupancy for kernel {index}")
        local_bytes.append(local)
        # The supervisor keeps just the last 16 kB of build diagnostics.
        counters = next((v for key, v in spills.items() if key.startswith(name)), None)
        if counters is not None and any(counters):
            spill_free = False
        print("Kernel", index, "local bytes", local, "spill stores/loads (bytes)",
              counters if counters is not None else "unavailable")
    return tuple(local_bytes), spill_free


def compare(rows, draws, peak_draw):
    """Price one export per transition. Intermediate audits only enter the wall check."""
    times = []
    prices = []
    common = []
    for phase, baseline in enumerate((MIXED, PLAIN)):
        blocks = rows[phase]
        before, after = raw(blocks, 0), raw(blocks, 1)
        left, right = blocks[-1][1]
        times.append((before+left+draws[phase][0], after+right+draws[phase][1]))
        common.append((before+left+peak_draw, after+right+peak_draw))
        old_peak = max(row[0][0] for row in blocks)
        new_peak = max(row[0][1] for row in blocks)
        prices.append(max(new_peak/1000, baseline*new_peak/old_peak, baseline*after/before))
        count = sum(row[3] for row in blocks)
        print(("Mixed", "Plain")[phase], "mean ms/step and signed/original mean and peak ratios",
              *(round(x, 9) for x in (before/count, after/count, after/before, new_peak/old_peak)))

    all_rows = rows[0]+rows[1]
    groups = [rows[0][i:i+2]+rows[1][i:i+2] for i in (0, 2)]
    groups.extend([row for row in all_rows if row[2] == order] for order in (0, 1))
    gains = [savings(raw(group, 0), raw(group, 1)) for group in groups]
    print("Arithmetic savings % by half then order", *(round(g, 7) for g in gains))
    passed = min(gains) > 0
    for name, charges in (("Actual draw and refresh", times), ("Common peak", common)):
        old, new = map(sum, zip(*charges, strict=True))
        phase_gains = [savings(a, b) for a, b in charges]
        total = savings(old, new)
        print(name, "ms", old, new, "speedup", round(old/new, 8), "mixed, plain, total savings %",
              *(round(g, 7) for g in (*phase_gains, total)))
        passed &= min(phase_gains) > 0 and total > 1
    print("Calibrated ms/step", *(round(p*1000, 9) for p in prices))
    return passed, tuple(prices), times


def measurements(point, report):
    d, reverse = pilot.POINTS[point], int(point == "low")
    if (report["calibration"] != "gfn-pair-"+point or report["odd"] != d
            or type(report["reverse"]) is not int or report["reverse"] != reverse
            or report["witness"] != 3):
        raise ValueError("wrong signed trial identity")
    lines = report["trial"].splitlines()
    if report["trial_stderr"] or len(lines) != 18 or lines[-1] != "PASS TRANSITION":
        raise ValueError("incomplete signed trial or extra output")
    if lines[0] != f"DEVICE Tesla T4 7.5 D {d} W 3":
        raise ValueError("unexpected device, base or witness")
    local, spill_free = resources(lines[1:6], report["build_stderr"])
    label = f"START {pilot.prefix(d)>>384:08X} GMP 0 27 28 DAMAGE 11 4194304"
    seed, before, after, first = pilot.times(lines[6], label, 4)
    wall = seed+before+after+first
    # Each START publication is a sum for both engines, a conservative ceiling.
    peak_export = max(seed, before, after)
    peak_draw = first
    draws = []
    for phase in (0, 1):
        draw, old, new = pilot.times(lines[7+phase], f"READY {phase}", 3)
        wall += draw+old+new
        draws.append((draw+old, draw+new))
        peak_draw = max(peak_draw, draw+old, draw+new)

    rows = [[], []]
    bits = "".join(f"{word:048b}" for word in pilot.words(d)[:33])
    for i, line in enumerate(lines[9:-1]):
        block = i//2
        phase = (i%2) ^ (block%2) ^ reverse
        order = int(block in (1, 2)) ^ phase ^ reverse
        length = 384+int(block == 3) if phase else 396
        triples = 0 if phase else bits.count("1", 396*block, 396*(block+1))
        label = f"MATCH {block} {phase} {order} {length} {triples}"
        six, old, new, left, right = pilot.times(line, label, 5)
        wall += length*(six+old+new)+left+right
        peak_export = max(peak_export, left, right)
        rows[phase].append(((old, new), (left, right), order, length))
    if wall > 1000*pilot.positive(str(report["trial_seconds"])):
        raise ValueError("timings exceed trial wall time")
    passed, prices, times = compare(rows, draws, peak_draw)
    passed &= spill_free and not any(local)
    print("Peak draw with refresh and peak export ms", peak_draw, peak_export, "passed", passed)
    return Result(passed, rows, prices, times, draws, peak_draw, peak_export, local)


def replay(point, attempt):
    """Validate an archived assignment, pinned source manifest, and both timing gates."""
    from gfn_pair_t4 import configuration

    trial = configuration(point)
    runner = gfn_t4.supervisor(trial)
    base = runner.latest(pilot.RACE/("cuda-"+trial.name), attempt)
    with redirect_stdout(None), redirect_stderr(None):
        report = gfn_t4.inspect_run(base, runner)
    manifest = sha256(json.dumps(report["source"], sort_keys=True).encode()).hexdigest()
    if manifest != MANIFESTS.get(point):
        raise ValueError("signed trial source manifest mismatch")
    ledger = json.loads((base/"budget.json").read_bytes())
    receipt, = ledger["history"]
    initial = receipt["initial_meter"]["balance"]
    final = receipt["release_meter"]["balance"]
    if ledger["initial_balance"] != initial or ledger["metered"] != max(0, initial-final):
        raise ValueError("inconsistent metered usage")
    print(point, base.name, "report SHA256", receipt["report_sha256"])
    print("Build, trial, received and idle seconds", round(report["build_seconds"], 3),
          round(report["trial_seconds"], 3), round(receipt["received"]-receipt["started"], 3),
          round(receipt["released"]-receipt["started"], 3))
    print("Meter checks", len(receipt.get("meter_checks", [])), "peak CU/hour", receipt["peak_rate"],
          "estimated and metered CU", round(ledger["elapsed_estimate"], 6), ledger["metered"])
    print(report["trial"].strip())
    with localcontext() as context:
        context.prec = 60
        return measurements(point, report)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("high")
    parser.add_argument("--low")
    args = parser.parse_args()
    results = [replay(point, key) for point, key in vars(args).items() if key]
    print("Accepted inputs", len(results) if all(r.passed for r in results) else 0)
