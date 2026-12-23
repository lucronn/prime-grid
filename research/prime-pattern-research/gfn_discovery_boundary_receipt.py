"""Check all archived parity boundary records and charge measured excess times."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from hashlib import sha256
import json
import re
from statistics import mean, median

from flint import ctx

import gfn_discovery_ordinary_stress as stress
from gfn_discovery_boundary_t4 import Trial
from gfn_discovery_direct_budget import DRAW, EXPORT, PREMIUM
from gfn_discovery_parity_rates import YEAR_MS
import gfn_t4


MANIFEST = "b3a200f309ea33b87aedff1b3d115a8abae3b356a558f6bd5a3d13af373b09b7"
IMPORT = D("160.2131")
BASE = (EXPORT, IMPORT, DRAW)


def parse(output):
    lines = iter(output.splitlines())

    def expect(text):
        if next(lines, None) != text:
            raise ValueError("expected " + text)

    def record(prefix, count, pattern):
        line = next(lines, "")
        fields = line.removeprefix(prefix + " ").split(" ")
        if not line.startswith(prefix + " ") or len(fields) != count:
            raise ValueError("incorrect record for " + prefix)
        if not all(re.fullmatch(pattern, field) and D(field) > 0 for field in fields):
            raise ValueError("invalid values for " + prefix)
        return tuple(map(D, fields))

    expect("DEVICE Tesla T4 7.5 40")
    readings = {484: [], 538: []}
    sensors = []
    for group in range(4):
        for slot in range(2):
            index = slot ^ (group & 1)
            d = (484, 538)[index]
            if group == 0:
                expect(f"CHECK {d} 2097152 50")
            sensors.append(record(f"SENSOR {group} {index}", 2, r"[0-9]{1,5}"))
            for part in range(6):
                prefix = f"SAMPLE {d} {6*group+part}"
                readings[d].append(record(prefix, 3, r"[0-9]{1,6}\.[0-9]{9}"))
            expect(f"AUDIT {group} {d} 2097152")
    expect(Trial.success)
    if next(lines, None) is not None:
        raise ValueError("unexpected trailing records")
    return readings, sensors


def reprice(case, pilot, full, peaks):
    spans = 318*case.jobs + PREMIUM*case.starts
    export, restart, draw = peaks
    charges = []
    for cost, reserve in ((pilot, 1), (full, 5)):
        extra = 684*max(0, export-EXPORT-reserve) + 683*max(0, draw-DRAW-reserve)
        extra += max(0, restart-IMPORT)
        charges.append(cost + spans*extra/YEAR_MS)
    return tuple(charges)


def evaluate(output):
    readings, sensors = parse(output)
    for unit, values in zip(("MHz", "Celsius"), zip(*sensors, strict=True), strict=True):
        print(unit, min(values), max(values))
    for d, rows in readings.items():
        for name, column in zip(("export", "import", "redraw"), zip(*rows, strict=True), strict=True):
            print("d", d, name, "ms mean, median, maximum",
                  *(round(metric(column), 9) for metric in (mean, median, max)))
    peaks = tuple(map(max, zip(*readings[484], *readings[538], strict=True)))
    print("Charged peaks before floors, export/import/redraw ms", *peaks)
    with redirect_stdout(None):
        schedules = stress.audit()
    passed = True
    for case, pilot, full in schedules:
        assert reprice(case, pilot, full, BASE) == (pilot, full)
        adjusted = reprice(case, pilot, full, peaks)
        total = max(adjusted)
        saving = 100*(1-total/stress.CAP)
        print("R density, pilot, integration, extra T4-years, saved %, speedup, 10% intact",
              case.density, *(round(value, 6) for value in
                              (*adjusted, total-max(pilot, full), saving, stress.CAP/total)),
              saving >= 10)
        passed &= total < stress.CAP
    if not passed:
        raise SystemExit("Checked boundary cost erased a modeled saving")


def verify(attempt):
    from mersenne_guarded_replay import RACE

    runner = gfn_t4.supervisor(Trial)
    folder = runner.latest(RACE / ("cuda-" + Trial.name), attempt)
    with redirect_stdout(None):
        report = gfn_t4.inspect_run(folder, runner)
    ledger = json.loads((folder / "budget.json").read_bytes())
    receipt, = ledger["history"]
    digest = sha256(json.dumps(report["source"], sort_keys=True).encode()).hexdigest()
    if digest != MANIFEST or receipt["zero_balance"] is not True or ledger["metered"] != 0:
        raise ValueError("unregistered payload or nonzero bill")
    print("Report", receipt["report_sha256"], "sources", digest)
    print("Checks, build, trial, receipt, release seconds", len(receipt["meter_checks"]),
          report["build_seconds"], report["trial_seconds"], receipt["received"]-receipt["started"],
          receipt["released"]-receipt["started"])
    with localcontext() as context, ctx.workprec(224):
        context.prec = 60
        evaluate(report["trial"])


def self_test():
    from types import SimpleNamespace

    fixture = ["DEVICE Tesla T4 7.5 40"]
    for group, order in enumerate(((484, 538), (538, 484), (484, 538), (538, 484))):
        for d in order:
            if not group:
                fixture.append(f"CHECK {d} 2097152 50")
            fixture.append(f"SENSOR {group} {int(d==538)} 600 75")
            for part in range(6):
                cycle = 6*group+part
                fixture.append(f"SAMPLE {d} {cycle} 2.000000000 3.000000000 4.000000000")
            fixture.append(f"AUDIT {group} {d} 2097152")
    fixture.append(Trial.success)
    output = "\n".join(fixture)
    readings, sensors = parse(output)
    assert len(sensors) == 8 and len(readings[484]) == len(readings[538]) == 24
    for old, new in (("50\n", "49\n"), ("SENSOR 1 1", "SENSOR 1 0"), ("538 23 ", "538 22 "),
                     ("2.000000000", "0.000000000"), ("3.000000000", "nan"), ("AUDIT", "FAIL"),
                     (Trial.success, ""), (Trial.success, Trial.success + "\nmore")):
        assert old in output
        try:
            parse(output.replace(old, new, 1))
        except ValueError:
            continue
        raise AssertionError("accepted damaged record")
    case = SimpleNamespace(jobs=1_600_004, starts=3_187_193)
    peaks = (EXPORT+2, IMPORT+1, DRAW+6)
    scale = (318*case.jobs + PREMIUM*case.starts) / YEAR_MS
    a, b = reprice(case, D(0), D(0), peaks)
    assert abs(a-scale*(684+1+5*683)) < D("1e-22")
    assert abs(b-scale*(1+683)) < D("1e-22")
    print("Synthetic 48 records, 8 rejections, two fee checks passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all checks")
    self_test()
