"""Validate the device chronology, independent checkpoints, timing and budget."""

from contextlib import redirect_stdout
from decimal import Decimal as D
from hashlib import sha256
import json
import re

from gfn_discovery_continuous_receipt import check_prefix
from gfn_discovery_match_receipt import native
import gfn_discovery_skipped_rates as timing
from gfn_discovery_skipped_t4 import Trial, parent
import gfn_t4


MANIFEST = "2ea2ae433e93e9a493c14d1758d3f3da33766b8b47b4554a586ec982f8afc74a"
WRAPS = (0, 1, 0, 1, 1, 0, 1, 0)


def read(report, trial=Trial):
    if report["trial_stderr"] or any(report.get(k) != v for k, v in trial.identity.items()):
        raise ValueError("unexpected trial identity or error output")
    joint = trial is not Trial
    d = trial.identity["multiplier"] if joint else 538
    witness, prefix, mixed_triples = {538: (3284, "1999FB1F", 799),
                                      484: (1212, "15E064A8", 800)}[d]
    build = report["build_stderr"]
    # Keep the two common exit kernels and comparison in both resource checks.
    standard = native(build)
    skipped = native(build.replace("parity_", "unused_").replace("folded_", "parity_"))
    lines = iter(report["trial"].splitlines())
    rows, sensors = {}, []
    boundaries = {a: [] for a in timing.ARMS}

    def expect(label):
        if next(lines, None) != label:
            raise ValueError("missing or incorrect "+label)

    def identical(label):
        line = next(lines, None)
        if line not in (label+" 0", label+" 1"):
            raise ValueError("invalid comparison flag for "+label)
        return int(line[-1])

    def values(label, count, pattern=r"[0-9]{1,6}\.[0-9]{6}"):
        line = next(lines, "")
        fields = line.removeprefix(label+" ").split(" ")
        if not line.startswith(label+" ") or len(fields) != count:
            raise ValueError("invalid record for "+label)
        if any(not re.fullmatch(pattern, x) or D(x)<=0 for x in fields):
            raise ValueError("invalid field for "+label)
        return tuple(map(D, fields))

    def sensor(group, slot):
        clock, temp = values(f"SENSOR {group} {slot}", 2, r"\d{1,4}")
        if clock>3000 or temp>120:
            raise ValueError("invalid sensor reading")
        sensors.append((clock, temp))

    if joint:
        expect(f"JOINT {d} S 48 K 1")
    expect("DEVICE Tesla T4 7.5 40 1")
    for a, regs in zip((1, 3), standard, strict=True):
        expect(f"PARITY KERNEL {a} {regs} 65536 1")
    for wrap in range(2):
        expect(f"WITNESS {witness+8*wrap} {1-wrap}")
        expect(f"WARM {wrap} {prefix} 3")
    expect(f"CHAIN START {prefix} 28 23068672 2097152 7")
    reference = [values(f"REFERENCE {i} {n}", 1)[0] for i, n in enumerate((28, 1612, 1565))]
    setup, = values("SETUP K", 1)
    for a, regs in zip((1, 3), skipped, strict=True):
        expect(f"SKIPPED KERNEL {a} {regs} 65536 1")
    warm = sum(identical(f"WARM K {p} 28") for p in range(2))
    spent = sum(reference)+setup
    end_ms = D(0)
    for r, wrap in enumerate(WRAPS):
        for phase, steps in enumerate(timing.STEPS):
            entry, generation, refresh = values(f"BEGIN {r} {phase} {wrap^phase}", 3)
            spent += entry+generation+refresh
            group = 2*r+phase
            for slot, arm in enumerate(timing.ORDERS[phase][r]):
                sensor(group, slot)
                key = f"{r} {phase} {arm}"
                triples = 0 if phase else mixed_triples
                record = values(f"TIMED {key} {steps} {triples}", 3)
                gpu, wall, midpoint = record
                if abs(wall-gpu)>gpu*D(".02") or midpoint-wall/2<end_ms-D(".000002"):
                    raise ValueError("inconsistent or overlapping clocks")
                rows[r, phase, arm] = record
                end_ms = midpoint+wall/2
                export, cold = values(f"BOUNDARY {key}", 2)
                boundaries[arm].append((max(export, entry), cold, generation+refresh))
                spent += wall+export+cold
            sensor(group, 2)
    ms = D(str(report["trial_seconds"]))*1000
    if not max(spent,end_ms) <= ms <= 1000*trial.window:
        raise ValueError("scored work exceeds trial duration")
    for p in range(2):
        expect(f"CHECK WARM {p} SK 2097152")
    equal = 0
    for r in timing.ROUNDS:
        for p in range(2):
            if joint:
                expect(f"PAIRED LIVE COLD {r} {p} 23068672 2097152")
                equal += 1
            else:
                equal += identical(f"RAW {r} {p} 23068672 2097152")
                for arm in timing.ARMS:
                    expect(f"CHECK LIVE COLD {r} {p} {arm} 2097152")
    expect(trial.success)
    if next(lines, None) is not None:
        raise ValueError("trailing records")
    timing.validate(rows)
    peaks = {key: tuple(map(max, zip(*vals, strict=True))) for key, vals in boundaries.items()}
    print(36 if joint else 68, "GMP comparisons. Bit-identical warm (of 2), paired endpoints (of 16)",
          warm, equal)
    print("Reference warm, mixed, plain ms", *reference)
    print("Boundary peaks S/K and K setup ms", peaks, setup)
    return rows, peaks, sensors, setup


def verify(attempt):
    from mersenne_guarded_replay import RACE

    runner = gfn_t4.supervisor(Trial)
    folder = runner.latest(RACE/("cuda-"+Trial.name), attempt)
    with redirect_stdout(None):
        report = gfn_t4.inspect_run(folder, runner)
    ledger = json.loads((folder/"budget.json").read_bytes())
    receipt, = ledger["history"]
    digest = sha256(json.dumps(report["source"], sort_keys=True).encode()).hexdigest()
    if digest != MANIFEST or receipt["zero_balance"] is not True or ledger["metered"] != 0:
        raise ValueError("unregistered sources or nonzero bill")
    print("Report", receipt["report_sha256"], "sources", digest)
    print("Meter checks, build, trial, receipt, release seconds", len(receipt["meter_checks"]),
          report["build_seconds"], report["trial_seconds"], receipt["received"]-receipt["started"],
          receipt["released"]-receipt["started"])
    check_prefix((folder/"source"/parent.HEADER).read_text())
    passed, cheaper = timing.evaluate(*read(report))
    print("Timing and pricing gates", passed, cheaper, "joint pass", passed and cheaper)
    return passed and cheaper


def fixture():
    from gfn_discovery_ordinary_receipt import fixture as ordinary_fixture

    sample = ordinary_fixture()
    build = sample["build_stderr"]
    added = build[build.index("Function properties for _ZN11parity_ring"):]
    added = added[:added.index("Function properties for _ZN11direct_exit")]
    prefix = sample["trial"].splitlines()
    begin = prefix.index("DEVICE Tesla T4 7.5 40 1")
    lines = prefix[begin:begin+8]
    for i, n in enumerate((28, 1612, 1565)):
        lines.append(f"REFERENCE {i} {n} 1000.000000")
    lines += ["SETUP K 2.000000", "SKIPPED KERNEL 1 64 65536 1", "SKIPPED KERNEL 3 64 65536 1",
              "WARM K 0 28 1", "WARM K 1 28 0"]
    now = 0
    for r, wrap in enumerate(WRAPS):
        for phase, orders in enumerate(timing.ORDERS):
            group = 2*r+phase
            lines.append(f"BEGIN {r} {phase} {wrap^phase} 5.000000 12.000000 3.000000")
            for slot, arm in enumerate(orders[r]):
                lines.append(f"SENSOR {group} {slot} 630 77")
                key = f"{r} {phase} {arm}"
                steps = timing.STEPS[phase]
                gpu = 5700 if arm == "S" else 5500
                lines.append(f"TIMED {key} {steps} {0 if phase else 799} {gpu:.6f} {gpu:.6f} {now+gpu//2:.6f}")
                now += gpu+100
                lines.append(f"BOUNDARY {key} 7.000000 9.000000")
            lines.append(f"SENSOR {group} 2 630 77")
    lines += ["CHECK WARM 0 SK 2097152", "CHECK WARM 1 SK 2097152"]
    for r in timing.ROUNDS:
        for phase in range(2):
            lines.append(f"RAW {r} {phase} 23068672 2097152 {phase}")
            lines.extend(f"CHECK LIVE COLD {r} {phase} {a} 2097152" for a in timing.ARMS)
    lines.append(Trial.success)
    return dict(Trial.identity, trial="\n".join(lines), trial_stderr="", trial_seconds=300,
                build_stderr=build+added.replace("parity_", "folded_"))


def self_test():
    report = fixture()
    log = report["trial"]
    changes = [dict(trial_stderr="error"), dict(rounds=6), dict(trial_seconds=180),
               dict(build_stderr=report["build_stderr"].replace("folded_ring", "parity_ring"))]
    for before, after in (
        ("WITNESS 3284 1", "WITNESS 3284 0"), ("1999FB1F", "1999FB1E"), ("2097152 7", "2097152 6"),
        ("SKIPPED KERNEL 3 64", "SKIPPED KERNEL 3 63"), ("SETUP K 2.", "SETUP K 0."),
        ("WARM K 0 28 1", "WARM K 0 28 2"), ("BEGIN 2 0 0", "BEGIN 2 0 1"), ("630 77", "0 77"),
        (" 799 ", " 796 "), ("K 1537", "K 1536"), ("TIMED 0 0 S", "TIMED 0 0 K"),
        ("5500.000000", "0.000000"), ("5700.000000", "6400.000000"), ("2850.000000", "2400.000000"),
        ("9.000000", "nan"), ("SENSOR 15 2", "SENSOR 15 3"), ("CHECK WARM 1 SK", "CHECK WARM 1 S"),
        ("RAW 7 1 23068672 2097152 1", "RAW 7 1 23068672 2097152 2"),
        ("CHECK LIVE COLD 5 1 K", "CHECK LIVE COLD 5 1 S"), (Trial.success, "PASS"),
        (Trial.success, Trial.success+"\ntrailing"),
    ):
        assert before in log
        changes.append(dict(trial=log.replace(before, after, 1)))
    with redirect_stdout(None):
        rows, peaks, sensors, setup = read(report)
        assert len(rows)==32 and len(sensors)==48 and setup==2
        assert peaks == {"S": (7, 9, 15), "K": (7, 9, 15)}
        for change in changes:
            try:
                read(dict(report, **change))
            except ValueError:
                continue
            raise AssertionError(f"accepted damaged {list(change)}")
    print("Mixed raw flags accepted and", len(changes), "damaged reports rejected")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all receipt controls")
    self_test()
