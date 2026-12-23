"""Replay a supervised T4 comparison of full and grouped GFN draw preparation offline."""

from argparse import ArgumentParser
from contextlib import redirect_stderr, redirect_stdout
from dataclasses import dataclass
from decimal import Decimal as D, localcontext
from hashlib import sha256
from itertools import permutations
import json
import re
from statistics import median

from gfn_bases import YEAR
from gfn_draw_t4 import Trial
import gfn_t4
from mersenne_guarded_replay import RACE


MANIFEST = "662ceca554f172a8ce6b659507a820b89a7166858e75405eafbab05343b365c6"
IDENTITY = dict(calibration="gfn-draw-transfer", odd=55_826_137_939, shift=4)
ORDERS = tuple("".join(order) for order in permutations("012")) * 2
MILLISECONDS = re.compile(r"(?:0|[1-9][0-9]*)\.[0-9]{7}")
PREVIOUS = D("23.203218")
PREPARATIONS = 683*(318*1_653_856 + D("1.05")*3_289_210)


def check_sources(recorded):
    """Match the archive to the regenerated headers and the frozen seven-file trial."""
    payload = Trial.payload()
    hashes = {name: sha256(body.encode()).hexdigest() for name, body in payload.items()}
    manifest = sha256(json.dumps(hashes, sort_keys=True).encode()).hexdigest()
    if (len(hashes) != 7 or set(hashes) != set(Trial.files) or
            hashes != recorded or manifest != MANIFEST):
        raise ValueError("draw trial differs from the pinned source manifest")


def check_identity(record):
    for key, value in IDENTITY.items():
        if type(record.get(key)) is not type(value) or record[key] != value:
            raise ValueError(f"incorrect draw identity field {key}")


def number(value):
    if type(value) not in (int, float) or not D(str(value)).is_finite():
        raise ValueError("expected a finite numeric receipt field")
    return value


@dataclass(frozen=True)
class Arm:
    total: D
    peak: D
    halves: tuple
    positions: tuple
    wins: int
    passed: bool
    charge_ms: D
    saved_years: D


@dataclass(frozen=True)
class Timing:
    primary: Arm
    secondary: Arm

    @property
    def passed(self):
        return self.primary.passed


def positions(times, arm):
    # Rows give timings in fixed arm order. Match four observations per arm
    # in each execution position, independently of the within-row win count.
    return tuple(sum(ms for order, ms in zip(ORDERS, times, strict=True) if order[i] == arm)
                 for i in range(3))


def compare(full, grouped, arm, size):
    total, peak = sum(grouped), max(grouped)
    halves = tuple((sum(full[i:i+6]), sum(grouped[i:i+6])) for i in (0, 6))
    slots = tuple(zip(positions(full, "0"), positions(grouped, arm), strict=True))
    wins = sum(new < old for old, new in zip(full, grouped, strict=True))
    passed = (wins >= 10 and total < sum(full) and peak < max(full) and
              all(new < old for old, new in halves+slots))
    ratio = total/sum(full)
    peak_ratio = peak/max(full)
    charge = max(D(10), peak, PREVIOUS*ratio, PREVIOUS*peak_ratio)
    saved = (PREVIOUS-charge)*PREPARATIONS/(1000*YEAR)
    print("Group", size, "total, median and peak ms", total, median(grouped), peak,
          "paired wins", wins, "passed", passed)
    print("Half totals ms (full, grouped)", *[(str(a), str(b)) for a, b in halves])
    print("Position totals ms (full, grouped)", *[(str(a), str(b)) for a, b in slots])
    print("Time saved %", round(100*(1-ratio), 6), "speedup", round(1/ratio, 6),
          "peak ratio", round(peak_ratio, 7))
    print("Isolated sensitivity, charge ms and T4-years saved", round(charge, 7), round(saved, 6))
    return Arm(total, peak, halves, slots, wins, passed, charge, saved)


def measurements(report):
    """Check the balanced schedule and apply the prespecified gate to group 128."""
    check_identity(report)
    lines = report["trial"].splitlines()
    if (report["trial_stderr"] != "" or len(lines) != 14 or
            lines[0] != "DEVICE Tesla T4 7.5" or lines[-1] != "PASS DRAW"):
        raise ValueError("incomplete draw trial or unexpected output")
    rows = []
    for index, (order, line) in enumerate(zip(ORDERS, lines[1:-1], strict=True)):
        fields = line.split(" ")
        if (len(fields) != 6 or fields[:3] != ["ROW", str(index), order] or
                not all(MILLISECONDS.fullmatch(ms) and D(ms) > 0 for ms in fields[3:])):
            raise ValueError(f"invalid draw order or timing on row {index}")
        rows.append(tuple(map(D, fields[3:])))
    wall = D(str(number(report["trial_seconds"])))
    if not 0 < wall <= Trial.window or sum(map(sum, rows)) > 1000*wall:
        raise ValueError("inconsistent draw trial wall time")
    full, primary, secondary = zip(*rows, strict=True)
    print("Full total, median and peak ms", sum(full), median(full), max(full))
    with localcontext() as context:
        context.prec = 60
        return Timing(compare(full, primary, "1", 128), compare(full, secondary, "2", 256))


def replay(attempt):
    """Verify the archived assignment, idle release, accounting and device output."""
    from mersenne_native_t4 import transport

    runner = gfn_t4.supervisor(Trial)
    base = runner.latest(RACE/("cuda-"+Trial.name), attempt)
    with redirect_stdout(None), redirect_stderr(None):
        report = gfn_t4.inspect_run(base, runner)
    check_sources(report["source"])
    ledger = json.loads((base/"budget.json").read_bytes())
    receipt, = ledger["history"]
    check_identity(receipt)
    meters = [receipt["initial_meter"], *receipt["meter_checks"], receipt["release_meter"]]
    if (receipt["zero_balance"] is not True or number(ledger["initial_balance"]) != 0 or
            number(ledger["metered"]) != 0 or any(number(m["balance"]) != 0 for m in meters)):
        raise ValueError("expected a zero-balance draw trial")
    elapsed = number(receipt["released"])-number(receipt["started"])
    received = number(receipt["received"])-receipt["started"]
    window = number(receipt["deadline"])-receipt["started"]-transport.RELEASE_RESERVE
    if not 0 < received <= window <= Trial.window:
        raise ValueError("draw trial exceeded its supervised work window")
    if (number(receipt["peak_rate"]) <= 0 or any(number(m["rate"]) < 0 for m in meters) or
            number(ledger["elapsed_estimate"]) != elapsed*receipt["ceiling"]/3600):
        raise ValueError("invalid draw trial rate or estimate")
    if (report["local_gmp"] is not False or number(report["build_seconds"]) <= 0 or
            number(report["trial_seconds"])+report["build_seconds"] > received):
        raise ValueError("invalid draw toolchain or build and trial duration")
    print(base.name, "report SHA256", receipt["report_sha256"])
    print("Supervised work window in seconds", window)
    print("Build, trial, received and idle seconds", round(report["build_seconds"], 3),
          round(report["trial_seconds"], 3), round(received, 3), round(elapsed, 3))
    print("Meter checks", len(receipt["meter_checks"]), "peak CU/hour", receipt["peak_rate"],
          "estimated and metered CU", round(ledger["elapsed_estimate"], 6), ledger["metered"])
    print(report["trial"].strip())
    return measurements(report)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("attempt")
    replay(parser.parse_args().attempt)
