"""Check real-grid GFN exponent schedules and interleaved T4 receipts offline."""

from argparse import ArgumentParser
from contextlib import redirect_stderr, redirect_stdout
from decimal import Decimal as D, localcontext
from hashlib import sha256
import json
from math import gcd
import re

from flint import fmpz
import gmpy2 as mp

import gfn_pair_replay as pair
from gfn_rounded_replay import Timing, check_slices
import gfn_t4


# Odd grid product, binary shift, reversed timing order, omitted odd component.
POINTS = {
    "one": (425_666_959_249, 1, 1, 1),
    "four": (55_826_137_939, 4, 0, 11),
}
MANIFESTS = {
    "four": "37ac2a61e18b88ece182440404af04d91fffc9244a84138cd4a0a3666c2ae38a",
    "one": "3e7469a56c92d63b23c62bf54c33596040ccb65e4d73a1619819ecd6cbcc7e60",
}


def exponent_head(point):
    """Enclose the first 3197 bits of (d * 2^shift)^(2^23) / (2W)."""
    d, shift, _, omitted = POINTS[point]
    retained, remainder = divmod(d, omitted)
    if remainder or gcd(retained, omitted) != 1:
        raise ValueError("incomplete omitted prime power")
    divisor = 1
    for prime, _ in fmpz(retained).factor():
        power = int(prime)
        while power < 1 << 37:
            power *= int(prime)
        divisor *= power
    if pow(d, 1 << 23, divisor):
        raise ArithmeticError("inexact exponent division")

    # The base and divisor are exact at this precision. Round both positive
    # operations outwards, avoiding construction of the full exponent.
    bounds = []
    for mode in (mp.RoundDown, mp.RoundUp):
        with mp.context(precision=3328, round=mode):
            value = mp.mpfr(d << shift)**(1 << 23)/(2*divisor)
            mantissa, exponent = value.as_mantissa_exp()
            bits = mantissa.bit_length()
            bounds.append((bits+exponent, int(mantissa) >> (bits-3197)))
    if bounds[0] != bounds[1]:
        raise ArithmeticError("ambiguous grid exponent prefix")
    return bounds[0][1]


def check_sources(point, trial, recorded):
    """Bind both archived schedule headers to an independently computed power."""
    payload = trial.payload()
    hashes = {name: sha256(text.encode()).hexdigest() for name, text in payload.items()}
    if hashes != recorded or sha256(json.dumps(hashes, sort_keys=True).encode()).hexdigest() != MANIFESTS[point]:
        raise ValueError("grid trial differs from the local source manifest")
    head = exponent_head(point)
    prefix = payload["quartet_schedule.h"].partition("constexpr Prefix prefix")[2].partition(";")[0]
    words = payload["gfn_export_schedule.h"]
    prefix_bits = head >> (3197-413)
    first = [prefix_bits >> 384]
    first.extend((prefix_bits >> (64*i)) & ((1 << 64)-1) for i in reversed(range(6)))
    schedule = [(head >> (48*i)) & ((1 << 48)-1) for i in reversed(range(66))]
    for text, expected in ((prefix, first), (words, schedule)):
        actual = [int(x, 16) for x in re.findall(r"0x([0-9a-fA-F]+)", text)]
        if actual != expected:
            raise ValueError("grid trial header differs from the certified exponent")


def measurements(point, report):
    """Check identity, physical prefix, mixed-bit counts, resources and both orders."""
    from gfn_grid_t4 import top_bits

    d, shift, reverse, _ = POINTS[point]
    identity = dict(odd=d, shift=shift, reverse=reverse, witness=3,
                    calibration="gfn-grid-trial-"+point)
    for key, value in identity.items():
        if type(report.get(key)) is not type(value) or report[key] != value:
            raise ValueError(f"incorrect grid identity field {key}")
    lines = report["trial"].splitlines()
    if report["trial_stderr"] or len(lines) != 23 or lines[-1] != "PASS TRANSITION":
        raise ValueError("incomplete grid trial or unexpected output")
    if lines[0] != f"DEVICE Tesla T4 7.5 D {d} W 3":
        raise ValueError("unexpected device, grid point or witness")
    head = exponent_head(point)
    if top_bits(point) != head:
        raise ArithmeticError("grid exponent prefix mismatch")
    local, spill_free = pair.resources(lines[1:6], report["build_stderr"])
    label = f"START {head >> 3168:08X} GMP 0 27 28 DAMAGE 11 4194304"
    seed, before, after, peak_draw = pair.pilot.times(lines[6], label, 4)
    wall = seed+before+after+peak_draw
    peak_export = max(seed, before, after)
    draws = []
    for phase, index in enumerate((7, 8, 17)):
        draw, old, new = pair.pilot.times(lines[index], f"READY {phase}", 3)
        wall += draw+old+new
        draws.append((draw+old, draw+new))
        peak_draw = max(peak_draw, draw+old, draw+new)

    blocks, totals, ratios = check_slices(lines[9:17])
    rows = [[], []]
    for block in range(4):
        first_phase = (block+reverse) % 2
        chunk = (head >> (3168-396*(block+1))) & ((1 << 396)-1)
        for index, phase in enumerate((first_phase, 1-first_phase)):
            order = (0, 1, 1, 0)[block] ^ phase ^ reverse
            count = 384+int(block == 3) if phase else 396
            triples = 0 if phase else chunk.bit_count()
            label = f"MATCH {block} {phase} {order} {count} {triples}"
            six, old, new, left, right = pair.pilot.times(blocks[2*block+index], label, 5)
            wall += count*(six+old+new)+left+right
            peak_export = max(peak_export, left, right)
            rows[phase].append(((old, new), (left, right), order, count))
    # Apply the pilot decision to the same eight blocks before extending
    # the mixed trajectory. The third draw also sets a common cost floor.
    passed, prices, times = pair.compare(rows, draws, peak_draw)
    passed &= spill_free and not any(local)
    for _, _, kernel in pair.KERNELS:
        pattern = (r"Function properties for _ZN"+kernel+r"\w*\s*\n"
                   r"\s*\d+ bytes stack frame, 0 bytes spill stores, 0 bytes spill loads")
        if not re.search(pattern, report["build_stderr"]):
            raise ValueError("missing zero-spill evidence for "+kernel)
    for group, (old, new) in sorted(totals.items()):
        print("Slice totals", *group, "original and signed ms", old, new,
              "savings %", round(pair.savings(old, new), 7))
        passed &= new < old
    extra, continuation, later_ratios = check_slices(lines[18:22])
    for block, line in enumerate(extra, start=4):
        chunk = (head >> (3168-396*(block+1))) & ((1 << 396)-1)
        order = (1, 0, 0, 1)[block-4] ^ reverse
        label = f"MATCH {block} 0 {order} 396 {chunk.bit_count()}"
        six, old, new, left, right = pair.pilot.times(line, label, 5)
        wall += 396*(six+old+new)+left+right
        peak_export = max(peak_export, left, right)
        rows[0].append(((old, new), (left, right), order, 396))
    if wall > 1000*pair.pilot.positive(str(report["trial_seconds"])):
        raise ValueError("timings exceed grid trial wall time")
    ratios[0].extend(later_ratios[0])
    for group, (old, new) in sorted(continuation.items()):
        print("Continuation", *group, "arithmetic savings %", round(pair.savings(old, new), 7))
    tail = rows[0][4:]
    times.append(tuple(pair.raw(tail, i)+tail[-1][1][i]+draws[2][i] for i in (0, 1)))
    for label, common in (("Actual", False), ("Common peak", True)):
        charged = [tuple(value-draw[i]+peak_draw if common else value
                         for i, value in enumerate(cost)) for cost, draw in zip(times, draws, strict=True)]
        old, new = map(sum, zip(*charged, strict=True))
        later = pair.savings(*charged[2])
        combined = pair.savings(old, new)
        print(label, "total ms", old, new, "continuation and overall savings %",
              round(later, 7), round(combined, 7))
        passed &= later > 0 and combined > 1
    # Retain the larger mixed price across the two successive transitions.
    peak = max(r[0][1] for r in tail)
    prices = (max(prices[0], peak/D(1000), pair.MIXED*peak/max(r[0][0] for r in tail),
                  pair.MIXED*pair.raw(tail, 1)/pair.raw(tail, 0)), prices[1])
    print("Wins by block and slice", sum(b < a for phase in rows for (a,b), *_ in phase),
          sum(r < 1 for phase in ratios for r in phase))
    print("Peak draw with refresh and export ms", peak_draw, peak_export, "passed", passed)
    return Timing(passed, rows, prices, times, draws, peak_draw, peak_export, local, ratios)


def replay(point, attempt):
    """Verify the supervisor's source artifacts, report, allowance and idle release."""
    from gfn_grid_t4 import configuration

    trial = configuration(point)
    runner = gfn_t4.supervisor(trial)
    base = runner.latest(pair.pilot.RACE/("cuda-"+trial.name), attempt)
    with redirect_stdout(None), redirect_stderr(None):
        report = gfn_t4.inspect_run(base, runner)
    check_sources(point, trial, report["source"])
    ledger = json.loads((base/"budget.json").read_bytes())
    receipt, = ledger["history"]
    if receipt["zero_balance"] is not True or ledger["initial_balance"] or ledger["metered"]:
        raise ValueError("expected a zero-balance grid trial")
    print(point, base.name, "report SHA256", receipt["report_sha256"])
    print("Build, trial, received and idle seconds", round(report["build_seconds"], 3),
          round(report["trial_seconds"], 3), round(receipt["received"]-receipt["started"], 3),
          round(receipt["released"]-receipt["started"], 3))
    print("Meter checks", len(receipt["meter_checks"]), "peak CU/hour", receipt["peak_rate"],
          "estimated and metered CU", round(ledger["elapsed_estimate"], 6), ledger["metered"])
    print(report["trial"].strip())
    with localcontext() as context:
        context.prec = 60
        return measurements(point, report)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("point", choices=POINTS)
    parser.add_argument("attempt")
    args = parser.parse_args()
    replay(args.point, args.attempt)
