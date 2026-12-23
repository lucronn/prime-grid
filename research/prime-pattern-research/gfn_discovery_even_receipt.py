"""Validate matched K and 15-bit B intervals and price a mixed-only change."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
import re


SCHEDULES = {484: (1212, "15E064A8", 800), 538: (3284, "1999FB1F", 799)}
CONVERSIONS = [f"_ZN10even_scale7convertILb{i}EEEvPjS1_" for i in (0, 1)]
ARMS = "KB"


def check_build(build):
    from gfn_discovery_match_receipt import native

    # The skipped parser checks both sets of transforms, direct_exit and
    # compare. B also has its own exit for the differently scaled fields.
    native(build.replace("direct_exit", "unused_exit").replace("folded_exit", "direct_exit"))
    names = re.findall(r"Function properties for (_ZN10even_scale\w+)", build)
    if sorted(names) != CONVERSIONS:
        raise ValueError("missing or unexpected scale conversion kernels")
    for name in CONVERSIONS:
        pattern = (rf"Function properties for {name}\n"
                   r"\s*0 bytes stack frame, 0 bytes spill stores, 0 bytes spill loads\n"
                   r"[^\n]*Used (\d+) registers\b([^\n]*)")
        (registers, details), = re.findall(pattern, build)
        shared = re.findall(r"(\d+) bytes smem\b", details)
        if not 0 < int(registers) <= 255 or shared not in ([], ["0"]):
            raise ValueError("invalid scale conversion resources")


def warmup(d):
    draw, prefix, _ = SCHEDULES[d]
    return [f"WITNESS {draw} 1", f"WARM 0 {prefix} 3",
            f"WITNESS {draw+8} 0", f"WARM 1 {prefix} 3",
            f"CHAIN START {prefix} 28 23068672 2097152 7"]


def times(line, label, count):
    values = line.removeprefix(label+" ").split(" ")
    if not line.startswith(label+" ") or len(values) != count or any(
            not re.fullmatch(r"[0-9]{1,6}\.[0-9]{6}", v) or D(v) <= 0 for v in values):
        raise ValueError("invalid duration for "+label)
    return tuple(map(D, values))


def normalize(lines, d):
    """Check all changed fields before replaying the 68-comparison grammar."""
    from gfn_discovery_skipped_receipt import Trial

    if len(lines) < 14 or lines[0] != f"EVEN {d} K 1 B 1 15" or lines[5:10] != warmup(d):
        raise ValueError("wrong trial, witness, warmup or chain")
    if lines[-1] != "PASS EVEN CARRY":
        raise ValueError("missing final pass")
    setup_k, = times(lines[4], "SETUP K", 1)
    legacy = [*lines[1:4], *warmup(538), *lines[10:13]]
    scales = {}
    labels = {"K": "S", "B": "K", "KB": "SK"}
    records = iter(lines[13:-1])
    for line in records:
        fields = line.split(" ")
        if "S" in fields or "SK" in fields:
            raise ValueError("stale arm label")
        if fields[0] == "TIMED":
            _, r, phase, arm, _, triples, _, _, _ = fields
            if triples != str(SCHEDULES[d][2] if phase == "0" else 0):
                raise ValueError("incorrect tripled-square count")
            if arm == "B":
                scales[int(r), int(phase)] = times(next(records, ""), f"SCALE {r} {phase}", 2)
            if phase == "0":
                fields[5] = "799"
        legacy.append(" ".join(labels.get(field, field) for field in fields))
    return "\n".join([*legacy, Trial.success]), setup_k, scales


def check_elapsed(lines, rows, setup, seconds):
    """Enforce the steady-clock gaps as well as total work and return per-arm costs."""
    reference = sum(D(line.split()[-1]) for line in lines[10:13])
    before = reference+sum(setup.values())
    boundaries = {}
    earliest = D(0)
    for line in lines:
        if line.startswith("BEGIN "):
            entry, generation, refresh = map(D, line.split()[-3:])
            if boundaries:
                earliest += entry+generation+refresh
            else:
                before += entry+generation+refresh
        if line.startswith("BOUNDARY "):
            _, r, phase, arm, export, restore = line.split()
            key = int(r), int(phase), arm
            _, host, midpoint = rows[key]
            # Midpoints and up to five intervening durations are rounded to ns.
            if midpoint-host/2 < earliest-D(".000005"):
                raise ValueError("insufficient time for intervening boundaries")
            earliest = midpoint+host/2+D(export)+D(restore)
            boundaries[key] = max(entry, D(export)), D(restore), generation+refresh
    if before+earliest > seconds*1000+D(".00001"):
        raise ValueError("setup, reference and timed work exceed trial duration")
    return boundaries


def read(report, trial):
    from gfn_discovery_skipped_receipt import Trial, read as original

    if not __debug__:
        raise RuntimeError("enable receipt checks")
    d = trial.identity["multiplier"]
    if d not in SCHEDULES or report.get("trial_stderr") != "" or any(
            type(report.get(k)) is not type(v) or report[k] != v for k, v in trial.identity.items()):
        raise ValueError("invalid trial identity or error output")
    if type(report.get("trial_seconds")) not in (int, float, D):
        raise ValueError("invalid trial duration")
    seconds = D(str(report["trial_seconds"]))
    if not seconds.is_finite() or not 0 < seconds <= trial.window:
        raise ValueError("trial duration outside pilot window")
    if not all(isinstance(report.get(k), str) for k in ("trial", "build_stderr")):
        raise ValueError("missing build or trial output")
    if not report["trial"].isascii():
        raise ValueError("non-ASCII trial output")
    check_build(report["build_stderr"])
    lines = report["trial"].splitlines()
    log, setup_k, scales = normalize(lines, d)
    with redirect_stdout(None):
        old, _, sensors, setup_b = original(dict(report, **Trial.identity, trial=log))
    rows = {(r, phase, "K" if arm == "S" else "B"): row
            for (r, phase, arm), row in old.items()}
    if len(scales) != 16 or any(sum(cost) >= rows[r, p, "B"][0] for (r, p), cost in scales.items()):
        raise ValueError("scale events exceed full GPU time")
    setup = {"K": setup_k, "B": setup_b}
    boundaries = check_elapsed(lines, rows, setup, seconds)
    warm, raw = (sum(int(line[-1]) for line in lines if line.startswith(label))
                 for label in ("WARM B ", "RAW "))
    print(d, "68 GMP comparisons, bit-identical warm of 2 and paired endpoints of 16", warm, raw)
    print("Setup K/B ms", setup_k, setup_b, "reference ms", *(line.split()[-1] for line in lines[10:13]))
    return rows, boundaries, sensors, setup, scales


def assess(report, trial):
    from gfn_discovery_joint_receipt import groups, timing
    from gfn_discovery_resident_price import evaluate

    with localcontext() as context:
        context.prec = 60
        rows, boundaries, sensors, setup, scales = read(report, trial)
        clocks, temps = zip(*sensors, strict=True)
        print("SM MHz and temperature limits", min(clocks), max(clocks), min(temps), max(temps))
        eligible = min(temps) >= 74
        worst = D(0)
        for phase, steps in enumerate(timing.STEPS):
            split = groups(phase)
            charges = [scales[r, phase] for r in timing.ROUNDS]
            name = ("mixed", "plain")[phase]
            print(name, "mean forward and backward GPU ms within B",
                  *(sum(v)/len(charges) for v in zip(*charges, strict=True)))
            for clock, label in enumerate(("GPU", "host")):
                sums = {key: tuple(sum(rows[r, phase, arm][clock] for r in selected) for arm in ARMS)
                        for key, selected in split.items()}
                ratios = {key: b/k for key, (k, b) in sums.items()}
                drift = max(abs(late/early-1) for early, late in
                            zip(sums["early"], sums["late"], strict=True))
                wins = sum(rows[r, phase, "B"][clock] < rows[r, phase, "K"][clock]
                           for r in timing.ROUNDS)
                gains = {key: round(100*(1-ratio), 6) for key, ratio in ratios.items()}
                print(name, label, "full K/B ms per step, paired wins of 8, max drift %",
                      *(round(v/(8*steps), 9) for v in sums["all"]), wins, round(100*drift, 6))
                print("Savings % overall, early, late, K/B first, warm 0/1, worst omission",
                      *(gains[key] for key in ("all", "early", "late", "S first", "K first",
                                              "warm 0", "warm 1")),
                      min(gains[f"omit {r}"] for r in timing.ROUNDS))
                eligible &= drift <= D(".02")
                if phase == 0:
                    worst = max(worst, *ratios.values())
            inclusive = []
            for arm in ARMS:
                keys = [(r, phase, arm) for r in timing.ROUNDS]
                total = sum(rows[k][1]+sum(boundaries[k]) for k in keys)
                inclusive.append(total)
            print(name, "host K/B with publication, redraw and restore ms, saving %",
                  *inclusive, round(100*(1-inclusive[1]/inclusive[0]), 6))
            if phase == 0:
                eligible &= inclusive[1] < inclusive[0]
        eligible &= worst < 1
        peak = max(max(rows[r, 0, "B"][:2]) for r in timing.ROUNDS)/timing.STEPS[0]
        peaks = tuple(map(max, zip(*boundaries.values(), strict=True)))
        print("Mixed B/K worst grouped ratio and B peak ms/step", round(worst, 10), round(peak, 9))
        print("Pricing B on full mixed intervals only, K elsewhere. R in the tariff denotes B.")
        cheaper = evaluate(worst, peak, sum(setup.values()), peaks)
        print("Mixed timing, price and joint pass", eligible, cheaper, eligible and cheaper)
        return eligible and cheaper


def fixture(trial):
    from gfn_discovery_match_receipt import PARITY
    from gfn_discovery_skipped_receipt import fixture as skipped

    d = trial.identity["multiplier"]
    sample = skipped()
    build = sample["build_stderr"]
    extras = [("_ZN"+name.replace("direct_exit", "folded_exit"), 43, shared)
              for name, _, shared, _ in PARITY if "direct_exit" in name]
    extras.extend((name, 22, 0) for name in CONVERSIONS)
    for name, regs, shared in extras:
        build += (f"Function properties for {name}\n"
                  "0 bytes stack frame, 0 bytes spill stores, 0 bytes spill loads\n"
                  f"Used {regs} registers, {shared} bytes smem\n")
    source = sample["trial"].splitlines()
    lines = [f"EVEN {d} K 1 B 1 15", *source[:3], "SETUP K 3.000000", *source[3:11]]
    labels = {"S": "K", "K": "B", "SK": "KB"}
    for line in source[11:-1]:
        fields = [labels.get(x, x) for x in line.split(" ")]
        lines.append(" ".join(fields))
        if fields[0] == "TIMED" and fields[3] == "B":
            lines.append(f"SCALE {fields[1]} {fields[2]} 1.000000 1.500000")
    log = "\n".join([*lines, trial.success])
    if d == 484:
        log = log.replace("WITNESS 3284", "WITNESS 1212").replace("WITNESS 3292", "WITNESS 1220")
        log = log.replace("1999FB1F", "15E064A8").replace(" 799 ", " 800 ")
    return dict(sample, **trial.identity, trial=log, build_stderr=build)


def self_test(configuration=None):
    if not __debug__:
        raise RuntimeError("enable synthetic receipt checks")
    if configuration is None:
        from gfn_discovery_even_t4 import configuration
    count = 0
    with redirect_stdout(None):
        for d, (draw, prefix, triples) in SCHEDULES.items():
            trial = configuration(d)
            sample = fixture(trial)
            rows, boundaries, sensors, setup, scales = read(sample, trial)
            assert len(rows) == len(boundaries) == 32 and len(sensors) == 48
            assert setup == {"K": 3, "B": 2} and len(scales) == 16
            assert set(scales.values()) == {(1, D("1.5"))}
            assert set(boundaries.values()) == {(7, 9, 15)}
            assert rows[0, 0, "B"][:2] == (5500, 5500)
            assert assess(sample, trial)
            log, build = sample["trial"], sample["build_stderr"]
            changes = [dict(trial_seconds=841), dict(trial_seconds=180), dict(bits=15.0),
                       dict(multiplier=500), dict(trial_stderr="error"), dict(build_stderr=build+build)]
            for old, new in (
                ("folded_ring", "parity_ring"), ("folded_exit", "direct_exit"),
                ("folded_transform", "parity_transform"), (CONVERSIONS[1], CONVERSIONS[0]),
                ("0 bytes spill loads\nUsed 22", "4 bytes spill loads\nUsed 22"),
                ("Used 22 registers", "Used 256 registers"),
                ("Used 22 registers, 0 bytes smem", "Used 22 registers, 8 bytes smem"),
            ):
                assert old in build
                changes.append(dict(build_stderr=build.replace(old, new, 1)))
            for old, new in (
                ("K 1 B 1 15", "K 1 B 1 16"), (f"WITNESS {draw} 1", "WITNESS 0 1"),
                (prefix, "00000000"), ("SETUP K 3.", "SETUP K 0."), ("SETUP B", "SETUP K"),
                ("SETUP K 3.", "SETUP K 140000."), ("REFERENCE 1 1612", "REFERENCE 1 1584"),
                ("SKIPPED KERNEL 3 64", "SKIPPED KERNEL 3 63"), ("WARM B 0", "WARM K 0"),
                ("TIMED 0 0 K", "TIMED 0 0 S"), ("TIMED 0 0 B", "TIMED 0 0 K"),
                (f"1584 {triples}", f"1584 {1599-triples}"), ("1537 0", "1537 1"),
                ("SCALE 0 0 1.000000 1.500000\n", ""), ("SCALE 0 0", "SCALE 0 1"),
                ("SCALE 0 0 1.", "SCALE 0 0 0."), ("1.000000 1.500000", "5498.500000 1.500000"),
                ("SENSOR 0 0", "SCALE 0 0 1.000000 1.500000\nSENSOR 0 0"),
                ("BOUNDARY 0 0 K 7.", "BOUNDARY 0 0 K 92."),
                ("5700.000000 5700.", "5700.000000 5500."), ("BEGIN 0 0 0", "BEGIN 0 0 1"),
                ("CHECK WARM 0 KB", "CHECK WARM 0 SK"),
                ("RAW 0 0 23068672 2097152 0", "RAW 0 0 23068672 2097152 2"),
                ("CHECK LIVE COLD 7 1 B", "CHECK LIVE COLD 7 1 K"), (trial.success, trial.success+"\ntail"),
            ):
                assert old in log
                changes.append(dict(trial=log.replace(old, new, 1)))
            for change in changes:
                try:
                    read(dict(sample, **change), trial)
                except ValueError:
                    continue
                raise AssertionError("accepted corrupted receipt "+str(list(change)))
            count += len(changes)

            def passes(text):
                return assess(dict(sample, trial=text), trial)

            assert not passes(log.replace("630 77", "630 73", 1))
            early, late = log.split("BEGIN 4 0 ")
            assert not passes(early+"BEGIN 4 0 "+late.replace("5700.000000 5700.", "5560.000000 5560."))
            # Test both clocks independently. K opening ties B in the mixed
            # phase even though the aggregate shows a gain on each clock.
            narrow = log.replace("5700.000000 5700.", "5550.000000 5550.")
            assert passes(narrow)
            for clock in (6, 7):
                lines = narrow.splitlines()
                for i, line in enumerate(lines):
                    if line.startswith("TIMED "):
                        fields = line.split()
                        if fields[2:4] == ["0", "K"] and int(fields[1]) in (0, 3, 5, 6):
                            fields[clock] = "5500.000000"
                            lines[i] = " ".join(fields)
                assert not passes("\n".join(lines))
            # Keep both conversions in the price even at sub-percent gains.
            close = log.replace("5700.000000 5700.", "5501.000000 5501.")
            assert passes(close)
            assert not passes(close.replace("BOUNDARY 0 1 B 7.", "BOUNDARY 0 1 B 64."))
    print("Synthetic K/B checks passed for both schedules and clocks, damaged receipts rejected", count)


if __name__ == "__main__":
    self_test()
