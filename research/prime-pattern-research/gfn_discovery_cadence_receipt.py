"""Verify a matched full-interval cadence trial and apply the frozen decision rules."""

from contextlib import redirect_stdout
from decimal import Decimal as D, InvalidOperation, localcontext
import json
import re

import gfn_discovery_cadence_rates as timing
from gfn_discovery_cadence_t4 import configuration
from gfn_discovery_continuous_receipt import check_prefix
from gfn_discovery_match_receipt import native
from gfn_grid_timing import exponent_head
import gfn_ring_sustained_replay as sustained
import gfn_t4
from gfn_warp_replay import receipt_parser
from gfn_warp_soak_replay import measurements


MANIFEST = "4f590b3c533bd8768041fd6abf4ea6a1a0bb381867c1bd73bb663046f8ada59c"
TRIAL = configuration("four")
READER = receipt_parser(configuration, {"four": {MANIFEST}})
READER.KERNELS = sustained.parser.KERNELS
WRAPS = (0, 1, 1, 0, 0, 1)


def control(report, bits, lines, other_ms):
    """Check every setup, damage, reference and kernel record in the V prefix."""
    assert int(bits[:29], 2) == 0x1384FA3E and bits[29:1613].count("1") == 796
    available = D(str(report["trial_seconds"])) - other_ms/1000
    if not 0 < available <= TRIAL.window:
        raise ValueError("scored work exceeds trial time")
    prefix = dict(report, trial="\n".join(lines), trial_seconds=available)
    checked = measurements("four", prefix, bits, reader=READER, damage=18, cycles=0,
                           reference_blocks=4, full_intervals=True)
    blocks = sustained.resources(prefix)
    if not checked.clean or min(blocks[5:7]) < 2 or blocks[7] < 3:
        raise ValueError("V occupancy or spills")


def read(report, bits):
    output = report["trial"].splitlines()
    if len(output) != 258 or output[-1] != TRIAL.success:
        raise ValueError("incomplete cadence report")
    regs = native(report["build_stderr"])
    rows, sensors = {}, []
    peaks = {"S": [], "F": []}
    lines = iter(output[88:-1])

    def expect(label):
        if next(lines, None) != label:
            raise ValueError("missing " + label)

    def fields(label, size, pattern=r"\d{1,6}\.\d{6}"):
        line = next(lines, "")
        values = line.removeprefix(label+" ").split(" ")
        if not line.startswith(label+" ") or len(values) != size:
            raise ValueError("unexpected record for " + label)
        if any(not re.fullmatch(pattern, x) or D(x) <= 0 for x in values):
            raise ValueError("invalid field for " + label)
        return tuple(map(D, values))

    def sensor(group, slot):
        clock, temp = fields(f"SENSOR {group} {slot}", 2, r"[0-9]{1,4}")
        if clock > 3000 or temp > 120:
            raise ValueError("invalid sensor sample")
        sensors.append((clock, temp))

    expect("DEVICE Tesla T4 7.5 40 1")
    for factor, reg in zip((1, 3), regs, strict=True):
        expect(f"PARITY KERNEL {factor} {reg} 65536 1")
    for wrap in (0, 1):
        expect(f"WITNESS {3284+8*wrap} {1-wrap}")
        expect(f"WARM {wrap} 1999FB1F 3")
    expect("CHAIN START 1999FB1F 28 23068672 2097152 7")
    reference = [fields(f"REFERENCE {i} {end}", 1)[0] for i, end in enumerate((28, 1612, 1565))]
    spent = sum(reference)
    end_ms = D(0)
    for r, wrap in enumerate(WRAPS):
        for phase, steps in enumerate(timing.STEPS):
            entry, generation, refresh = fields(f"BEGIN {r} {phase} {wrap^phase}", 3)
            spent += entry + generation + refresh
            group = 2*r + phase
            for slot, arm in enumerate(timing.ORDERS[phase][r]):
                sensor(group, slot)
                triples = 0 if phase else (796 if arm == "V" else 799)
                key = f"{r} {phase} {arm}"
                values = fields(f"TIMED {key} {steps} {triples}", 3)
                gpu, wall, midpoint = values
                # There are two independent clocks and six printed fractional places.
                if abs(wall-gpu) > gpu*D(".02") or midpoint-wall/2 < end_ms-D(".000002"):
                    raise ValueError("inconsistent or overlapping clocks")
                rows[r, phase, arm] = values
                end_ms = midpoint + wall/2
                spent += wall
                if arm != "V":
                    publish, cold = fields(f"BOUNDARY {key}", 2)
                    peaks[arm].append((max(publish, entry), cold, generation+refresh))
                    spent += publish + cold
            sensor(group, 3)
    if end_ms > 1000*D(str(report["trial_seconds"])):
        raise ValueError("midpoint outside trial")
    for wrap in (0, 1):
        expect(f"CHECK WARM {wrap} 2097152")
    for r in range(6):
        for phase in range(2):
            expect(f"CHECK PAIR {r} {phase} 23068672 2097152")
            for arm in "SF":
                expect(f"CHECK COLD {r} {phase} {arm} 2097152")
    if next(lines, None) is not None:
        raise ValueError("trailing cadence records")
    control(report, bits, output[:88]+output[-1:], spent)
    timing.validate(rows)
    assert len(sensors) == 48 and len(rows) == 36
    maxima = {arm: tuple(map(max, zip(*values, strict=True))) for arm, values in peaks.items()}
    return rows, maxima, sensors, reference


def evaluate(parsed):
    rows, peaks, sensors, reference = parsed
    clocks, temperatures = zip(*sensors, strict=True)
    print("38 GMP checks, 12 word and parity comparisons, 12 V endpoints")
    print("Reference warm, mixed, plain ms", *reference)
    print("SM MHz range, temperature range", min(clocks), max(clocks),
          min(temperatures), max(temperatures))
    for arm, values in peaks.items():
        print(arm, "export, cold and redraw peaks ms", *values)
    rates, passed = timing.evaluate(rows)
    hot = min(temperatures) >= 74
    print("All boundaries hot", hot)
    return rates, peaks, hot and passed


def verify(attempt):
    if not __debug__:
        raise RuntimeError("enable receipt checks")
    from gfn_discovery_cadence_cost import price
    from mersenne_guarded_replay import RACE

    runner = gfn_t4.supervisor(TRIAL)
    folder = runner.latest(RACE/("cuda-"+TRIAL.name), attempt)
    with redirect_stdout(None):
        report = gfn_t4.inspect_run(folder, runner)
    ledger = json.loads((folder/"budget.json").read_bytes())
    receipt, = ledger["history"]
    if receipt["zero_balance"] is not True or ledger["metered"] != 0:
        raise ValueError("expected a zero-balance trial and zero metered usage")
    print("Report", receipt["report_sha256"], "meter checks", len(receipt["meter_checks"]))
    print("Build, trial, receipt, release seconds", report["build_seconds"], report["trial_seconds"],
          receipt["received"]-receipt["started"], receipt["released"]-receipt["started"])
    files = folder/"source"
    bits = READER.check_sources("four", files, report["source"])
    check_prefix((files/"parity_schedule.h").read_text())
    with localcontext() as context:
        context.prec = 60
        rates, peaks, passed = evaluate(read(report, bits))
        cheaper = price(rates, peaks)
    print("Timing and pricing gates", passed, cheaper, "joint pass", passed and cheaper)
    return passed and cheaper


def fixture():
    """Exercise the real V setup with a 385-step last block and synthetic scoring."""
    from gfn_discovery_ordinary_receipt import fixture as ordinary_fixture

    report = ordinary_fixture()
    lines = report["trial"].splitlines()[:96]
    lines[72] = lines[72].replace("1 3 384", "1 3 385")
    lines[78] = lines[78].replace("5 5 64", "5 5 65")
    for i, end in enumerate((28, 1612, 1565)):
        lines.append(f"REFERENCE {i} {end} 1000.000000")
    now = 0
    for r in range(6):
        for phase, orders in enumerate(timing.ORDERS):
            group = 2*r+phase
            lines.append(f"BEGIN {r} {phase} {WRAPS[r]^phase} 5.000000 12.000000 3.000000")
            for slot, arm in enumerate(orders[r]):
                lines.append(f"SENSOR {group} {slot} 630 77")
                key = f"{r} {phase} {arm}"
                steps = timing.STEPS[phase]
                triples = 0 if phase else (796 if arm == "V" else 799)
                gpu = {"V": 7000, "F": 5600, "S": 5700}[arm]
                lines.append(f"TIMED {key} {steps} {triples} {gpu:.6f} {gpu:.6f} {now+gpu//2:.6f}")
                now += gpu+100
                if arm != "V":
                    lines.append(f"BOUNDARY {key} 7.000000 9.000000")
            lines.append(f"SENSOR {group} 3 630 77")
    lines += ["CHECK WARM 0 2097152", "CHECK WARM 1 2097152"]
    for r in range(6):
        for phase in range(2):
            lines.append(f"CHECK PAIR {r} {phase} 23068672 2097152")
            lines.extend(f"CHECK COLD {r} {phase} {a} 2097152" for a in "SF")
    lines.append(TRIAL.success)
    return dict(report, trial="\n".join(lines), calibration=TRIAL.name)


def self_test():
    bits = f"{exponent_head('four'):03197b}"
    report = fixture()
    log = report["trial"]
    changes = [
        dict(trial_stderr="unexpected"), dict(calibration="old"),
        dict(trial_seconds=235), dict(build_stderr=""),
    ]
    for before, after in (
        ("DAMAGE 18", "DAMAGE 17"), ("1 3 385", "1 3 384"), ("SLICE 5 5 65", "SLICE 5 5 64"),
        ("WITNESS 3284 1", "WITNESS 3284 0"), ("PARITY KERNEL 3 64", "PARITY KERNEL 3 63"),
        ("REFERENCE 2 1565", "REFERENCE 2 1564"), ("BEGIN 2 0 1", "BEGIN 2 0 0"),
        ("SENSOR 11 3", "SENSOR 11 2"), ("630 77", "0 77"), (" 799 ", " 796 "),
        (" 796 ", " 799 "), ("F 1537", "F 1536"), ("TIMED 0 0 F", "TIMED 0 0 S"),
        ("5600.000000", "0.000000"), ("5700.000000", "6400.000000"),
        ("2800.000000", "2400.000000"), ("9.000000", "nan"), ("CHECK PAIR 1 1", "CHECK PAIR 1 0"),
        ("CHECK COLD 5 1 F 2097152", "CHECK COLD 5 1 S 2097152"), (TRIAL.success, "PASS"),
        (TRIAL.success, TRIAL.success+"\ntrailing"),
    ):
        assert before in log
        changes.append(dict(trial=log.replace(before, after, 1)))
    with redirect_stdout(None):
        _, peaks, passed = evaluate(read(report, bits))
        assert passed and peaks == {"S": (7, 9, 15), "F": (7, 9, 15)}
        cool = dict(report, trial=log.replace("630 77", "630 73", 1))
        assert not evaluate(read(cool, bits))[2]
        for change in changes:
            try:
                read(dict(report, **change), bits)
            except (ValueError, StopIteration, InvalidOperation):
                continue
            raise AssertionError(f"accepted damaged {list(change)}")
    print("Matched chronology, cold boundary rejection and", len(changes), "damaged reports passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable receipt checks")
    self_test()
