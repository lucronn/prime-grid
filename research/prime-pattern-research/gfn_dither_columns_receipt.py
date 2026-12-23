"""Validate the four-arm T4 column comparison and its archived receipt offline."""

from contextlib import redirect_stderr, redirect_stdout
from hashlib import sha256
import json

from gfn_dither_export_t4 import words
from gfn_dither_replay import positive
from gfn_dither_t4 import POINTS
from gfn_packed_schedule import prefix
import gfn_t4
from mersenne_guarded_replay import RACE


MANIFESTS = {
    "high": "6c84a53b356b7a4b98eb8a8feac069a1b05c6eec2c086f46f67dc3d22edd25f2",
    "low": "665abe0608a2264bfef5c7aed9986e012cd19aaab8b7e0141fcb5a95930847eb",
}
ORDERS = ("0132", "1203", "2310", "3021")


def check_kernel(line, index):
    """Check block resources against the T4 thread, shared and register limits."""
    tag, number, regs, local, shared, active = line.split()
    if (tag, number) != ("KERNEL", str(index)):
        raise ValueError(f"expected kernel {index}")
    regs, local, shared, active = map(int, (regs, local, shared, active))
    threads = 512 if index < 5 else 256
    expected_shared = 32768 if index < 9 else 16384
    if not 0 < regs <= 255 or local < 0 or shared != expected_shared:
        raise ValueError(f"invalid resources for kernel {index}")
    # Turing allocates registers in units of 256 per warp.
    per_block = threads * ((regs + 7) // 8 * 8)
    limit = min(1024 // threads, 65536 // shared, 65536 // per_block)
    if not 0 < active <= limit:
        raise ValueError(f"impossible occupancy for kernel {index}")


def times(line, expected, count):
    fields = line.split()
    if len(fields) != len(expected.split()) + count or fields[:-count] != expected.split():
        raise ValueError(f"expected {expected} followed by {count} timings")
    return tuple(positive(value) for value in fields[-count:])


def measurements(report):
    """Return checked rows by phase and block, and peak refresh and export costs."""
    d, reverse = report["odd"], report["reverse"]
    point = "low" if reverse else "high"
    if (type(reverse) is not int or reverse not in (0, 1) or d != POINTS[point]
            or report["calibration"] != "gfn-columns-" + point or report["witness"] != 3):
        raise ValueError("wrong column trial identity")
    lines = report["trial"].splitlines()
    if report["trial_stderr"] or len(lines) != 30 or lines[-1] != "PASS COLUMNS":
        raise ValueError("incomplete column trial or extra output")
    if lines[0] != f"DEVICE Tesla T4 7.5 D {d} W 3":
        raise ValueError("unexpected device, base or witness")
    records = iter(lines[1:-1])
    for index in range(17):
        check_kernel(next(records), index)
    start = f"START {prefix(d) >> 384:08X} GMP 0 27 28 DAMAGE 6 EXACT 1 4194304"
    seed, before, after, draw = times(next(records), start, 4)
    spent = seed + before + after + draw
    conversion = max(seed, before, after)
    for phase in (0, 1):
        refresh, = times(next(records), f"READY {phase}", 1)
        draw = max(draw, refresh)
        spent += refresh

    # Block boundaries cut through the packed 48-bit words.
    mixed = "".join(f"{word:048b}" for word in words(d)[:33])
    rows = [[], []]
    for block, base_order in enumerate(ORDERS):
        for j in (0, 1):
            phase = j ^ (block & 1) ^ reverse
            order = base_order[::-1] if phase ^ reverse else base_order
            if phase:
                length = 385 if block == 3 else 384
                triples = 0
            else:
                length = 396
                triples = mixed.count("1", block * length, (block + 1) * length)
            expected = f"MATCH {block} {phase} {order} {length} {triples}"
            values = times(next(records), expected, 9)
            six, arms, checks = values[0], values[1:5], values[5:]
            spent += length * (six + sum(arms)) + sum(checks)
            conversion = max(conversion, *checks)
            rows[phase].append((arms, checks, order, length))
    if spent > 1000 * positive(str(report["trial_seconds"])):
        raise ValueError("reported timings exceed trial wall time")
    return rows, draw, conversion


def replay(point, attempt):
    """Verify the supervisor receipt and pinned sources before printing trial data."""
    from gfn_dither_columns_t4 import configuration

    trial = configuration(point)
    runner = gfn_t4.supervisor(trial)
    base = runner.latest(RACE / ("cuda-" + trial.name), attempt)
    with redirect_stdout(None), redirect_stderr(None):
        report = gfn_t4.inspect_run(base, runner)
    digest = sha256(json.dumps(report["source"], sort_keys=True).encode()).hexdigest()
    if digest != MANIFESTS[point]:
        raise ValueError("column trial source manifest mismatch")
    results = measurements(report)

    # inspect_run checks the meter samples, assignment, release and report hash.
    ledger = json.loads((base / "budget.json").read_bytes())
    receipt, = ledger["history"]
    initial = receipt["initial_meter"]["balance"]
    final = receipt["release_meter"]["balance"]
    if ledger["initial_balance"] != initial or ledger["metered"] != max(0, initial - final):
        raise ValueError("inconsistent metered usage")
    print(point, base.name, "report SHA256", receipt["report_sha256"])
    print("Meter checks", len(receipt.get("meter_checks", [])), "peak CU/hour", receipt["peak_rate"],
          "estimated and metered CU", round(ledger["elapsed_estimate"], 6), ledger["metered"])
    print("Build, trial, receipt and idle seconds", round(report["build_seconds"], 3),
          round(report["trial_seconds"], 3), round(receipt["received"] - receipt["started"], 3),
          round(receipt["released"] - receipt["started"], 3))
    print(report["trial"].strip())
    return results
