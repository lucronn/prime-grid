"""Validate a connected d=484 signed-transform trial and score its six later rounds."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
import re

from gfn_discovery_match_receipt import PARITY, native


ORDERS = ("KEM", "MEK", "KME", "EMK", "MEK", "KEM", "EKM", "MKE")
STEMS = {"K": "folded", "M": "middle", "E": "signed"}
STEPS = 1584
TRIPLES = (800, 812, 801, 800)
SCORED = range(2, 8)
SHAPE = "23068672 2097152"
SUCCESS = "PASS SIGNED MIDDLE"


def transform_registers(build, stem):
    """The six-letter namespaces share the carry and comparison kernels."""
    renamed = build.replace("parity_", "unused_").replace(stem+"_", "parity_")
    return native(renamed)


def signed_registers(build):
    return {arm: transform_registers(build, stem) for arm, stem in STEMS.items()}


def read(report, *, orders=ORDERS, success=SUCCESS, registers=signed_registers,
         reference_end=6364):
    """Check every arm, including the two unscored rounds and their checkpoints."""
    if report.get("trial_stderr") != "":
        raise ValueError("unexpected trial stderr")
    lines = iter(report["trial"].splitlines())

    def expect(label):
        if next(lines, None) != label:
            raise ValueError("missing or incorrect "+label)

    def times(label, count):
        line = next(lines, "")
        fields = line.removeprefix(label+" ").split(" ")
        if not line.startswith(label+" ") or len(fields) != count:
            raise ValueError("invalid timing record for "+label)
        if any(not re.fullmatch(r"[0-9]{1,6}\.[0-9]{6}", x) or D(x)<=0 for x in fields):
            raise ValueError("invalid duration for "+label)
        return tuple(map(D, fields))

    sensors = []

    def sensor(r, slot):
        match = re.fullmatch(rf"SENSOR {r} {slot} ([0-9]{{1,4}}) ([0-9]{{1,3}})", next(lines, ""))
        if not match or not 0 < int(match[1]) <= 3000 or not 0 < int(match[2]) <= 120:
            raise ValueError(f"invalid sensor reading at {r} {slot}")
        if r in SCORED:
            sensors.append((int(match[1]), int(match[2])))

    build = report["build_stderr"]
    expect("DEVICE Tesla T4 7.5 40 1")
    for factor, regs in zip((1, 3), native(build), strict=True):
        expect(f"PARITY KERNEL {factor} {regs} 65536 1")
    for i, draw in enumerate((1212, 1220)):
        expect(f"WITNESS {draw} {1-i}")
        expect(f"WARM {i} 15E064A8 3")
    expect(f"CHAIN START 15E064A8 28 {SHAPE} 7")
    setup = {}
    for arm, counts in registers(build).items():
        setup[arm], = times(f"SETUP {arm}", 1)
        for factor, regs in zip((1, 3), counts, strict=True):
            expect(f"KERNEL {arm} {factor} {regs} 65536 1")

    spent = sum(setup.values())
    ends = (28, 1612, 3196, 4780, 6364)
    # A cached replay may independently regenerate only a prescribed prefix.
    # The caller must verify the cached endpoints before requesting that mode.
    if reference_end not in ends:
        raise ValueError("invalid reference endpoint")
    for start, end in zip((1, 29, 1613, 3197, 4781), ends, strict=True):
        duration, = times(f"REFERENCE {start} {end}", 1)
        spent += duration
        if end == reference_end:
            break
    rows, boundaries = {}, {}
    # The host clock starts at the first TIMED measurement. All further
    # checkpoints and redraws use the same steady clock between measurements.
    earliest = D(0)
    for r, order in enumerate(orders):
        block = r//2
        start, end = ends[block]+1, ends[block+1]
        redraw = sum(times(f"BEGIN {r} {start} {STEPS} {TRIPLES[block]}", 2))
        spent += redraw
        if r:
            earliest += redraw
        for slot, arm in enumerate(order):
            sensor(r, slot)
            gpu, host, midpoint = times(f"TIMED {r} {arm}", 3)
            if abs(gpu-host) > D(".02")*gpu or midpoint-host/2 < earliest-D(".000004"):
                raise ValueError(f"inconsistent or overlapping clocks at {r} {arm}")
            export, restore = times(f"BOUNDARY {r} {arm}", 2)
            earliest = midpoint+host/2+export+restore
            spent += host+export+restore
            rows[r, arm] = gpu, host
            boundaries[r, arm] = export, restore, redraw
        sensor(r, len(order))
        expect(f"MATCH {r} {end} {SHAPE}")
        if r in (1, 3, 5):
            expect(f"RESTART {r} {end}")
    expect("VERIFIED WARM 28 2")
    for r in range(len(orders)):
        end = ends[r//2+1]
        label = "VERIFIED" if end <= reference_end else "PAIRED"
        expect(f"{label} {r} {end} LIVE+COLD {SHAPE}")
    expect(success)
    if next(lines, None) is not None:
        raise ValueError("unexpected trailing trial records")
    seconds = D(str(report["trial_seconds"]))
    if not seconds.is_finite() or not max(spent, earliest) <= 1000*seconds <= 660_000:
        raise ValueError("trial exceeds reported duration")
    return rows, boundaries, sensors, setup


def score(arm, rows, boundaries, hot, setup, *, orders=ORDERS):
    """Use ratios of matched sums and keep the least favorable clock and group."""
    groups = {"all": SCORED, "early": range(2, 5), "late": range(5, 8)}
    for first in ("K", arm):
        other = arm if first == "K" else "K"
        groups[first] = [r for r in SCORED if orders[r].index(first) < orders[r].index(other)]
    for start in (2, 4, 6):
        groups[start] = (start, start+1)
    for omit in SCORED:
        groups["omit "+str(omit)] = [r for r in SCORED if r != omit]

    eligible = hot
    worst = D(0)
    for clock, label in enumerate(("GPU", "host")):
        sums = {key: tuple(sum(rows[r, a][clock] for r in indexes) for a in ("K", arm))
                for key, indexes in groups.items()}
        ratios = {key: candidate/control for key, (control, candidate) in sums.items()}
        wins = sum(rows[r, arm][clock] < rows[r, "K"][clock] for r in SCORED)
        drift = [abs(late-early)/early for early, late in zip(sums["early"], sums["late"], strict=True)]
        worst = max(worst, *ratios.values())
        passed = wins >= 5 and ratios["all"] <= D(".995") and max(drift) <= D(".02")
        eligible &= passed and max(ratios.values()) < 1
        gains = {key: round(100*(1-ratio), 6) for key, ratio in ratios.items()}
        omitted = min(gains["omit "+str(r)] for r in SCORED)
        print(arm, label, "wins of 6", wins, "drift % K/arm", *(round(100*x, 6) for x in drift))
        print("Savings % pooled, halves, K/arm first, blocks, worst omission",
              *(gains[k] for k in ("all", "early", "late", "K", arm, 2, 4, 6)), omitted)
    peak = max(max(rows[r, arm]) for r in SCORED)/STEPS
    charges = [boundaries[r, a] for r in SCORED for a in ("K", arm)]
    peaks = tuple(map(max, zip(*charges, strict=True)))
    print(arm, "eligible", eligible, "worst ratio", round(worst, 10), "peak ms/step",
          round(peak, 9), "setup, export, restore, redraw ms", setup, *peaks)
    return eligible, worst, peak, setup, peaks


def assess_rows(rows, boundaries, sensors, setup, *, orders):
    """Return timing eligibility and measured costs for each challenger."""
    with localcontext() as context:
        context.prec = 60
        clocks, temps = zip(*sensors, strict=True)
        print("Scored SM MHz and temperature ranges", min(clocks), max(clocks), min(temps), max(temps))
        hot = min(temps) >= 74
        return {
            arm: score(arm, rows, boundaries, hot, max(setup["K"], setup[arm]), orders=orders)
            for arm in setup if arm != "K"
        }


def assess(report):
    with localcontext() as context:
        context.prec = 60
        return assess_rows(*read(report), orders=ORDERS)


def fixture():
    """Build a complete synthetic receipt without using any device data."""
    build = []
    for symbol, _, shared, _ in PARITY:
        if "GLOBAL" in symbol:
            symbol = "1_GLOBAL__N__1_gfn_discovery_match_trial_cu_17compareEPKjS1_S1_PKhS3_S3_Pj"
        stems = ("parity", *STEMS.values()) if "parity_" in symbol else ("parity",)
        for stem in stems:
            name = symbol.replace("parity_", stem+"_")
            build.extend([f"Function properties for _ZN{name}",
                          "  0 bytes stack frame, 0 bytes spill stores, 0 bytes spill loads",
                          f"  Used 64 registers, {shared} bytes smem"])
    lines = ["DEVICE Tesla T4 7.5 40 1", "PARITY KERNEL 1 64 65536 1", "PARITY KERNEL 3 64 65536 1",
             "WITNESS 1212 1", "WARM 0 15E064A8 3", "WITNESS 1220 0", "WARM 1 15E064A8 3",
             f"CHAIN START 15E064A8 28 {SHAPE} 7"]
    for arm in STEMS:
        lines.extend([f"SETUP {arm} 30.000000", f"KERNEL {arm} 1 64 65536 1",
                      f"KERNEL {arm} 3 64 65536 1"])
    for start, end in ((1, 28), (29, 1612), (1613, 3196), (3197, 4780), (4781, 6364)):
        lines.append(f"REFERENCE {start} {end} 1000.000000")
    now = 0
    for r, order in enumerate(ORDERS):
        end = 28+STEPS*(1+r//2)
        lines.append(f"BEGIN {r} {end-STEPS+1} 1584 {TRIPLES[r//2]} 8.000000 4.000000")
        for slot, arm in enumerate(order):
            duration = {"K": 6000, "M": 5940, "E": 5970}[arm]
            lines.extend([f"SENSOR {r} {slot} 855 75",
                          f"TIMED {r} {arm} {duration:.6f} {duration:.6f} {now+duration/2:.6f}",
                          f"BOUNDARY {r} {arm} 7.000000 9.000000"])
            now += duration+100
        lines.extend([f"SENSOR {r} 3 855 75", f"MATCH {r} {end} {SHAPE}"])
        if r in (1, 3, 5):
            lines.append(f"RESTART {r} {end}")
    lines.append("VERIFIED WARM 28 2")
    for r in range(8):
        lines.append(f"VERIFIED {r} {28+STEPS*(1+r//2)} LIVE+COLD {SHAPE}")
    return dict(trial="\n".join([*lines, SUCCESS]), trial_seconds=180, trial_stderr="",
                build_stderr="\n".join(build))


def self_test():
    sample = fixture()
    log = sample["trial"]
    broken = [dict(trial_seconds=140), dict(trial_seconds=661), dict(trial_stderr="error"),
              dict(build_stderr=sample["build_stderr"].replace("middle_ring", "other_ring"))]
    for old, new in (("KERNEL E 1 64", "KERNEL E 1 63"), ("REFERENCE 1613", "REFERENCE 1612"),
                     ("1584 812", "1584 801"), ("SENSOR 7 3", "SENSOR 7 2"),
                     ("TIMED 3 E", "TIMED 3 M"), ("3000.000000", "2800.000000"),
                     ("6000.000000", "5200.000000"), ("9.000000", "NaN"),
                     ("BOUNDARY 0 K 7.", "BOUNDARY 0 K 93."),
                     ("MATCH 4 4780", "MATCH 4 4779"), ("RESTART 5", "RESTART 6"),
                     ("VERIFIED 6 6364", "VERIFIED 6 4780"), (SUCCESS, SUCCESS+"\ntrailing")):
        assert old in log
        broken.append(dict(trial=log.replace(old, new, 1)))
    with redirect_stdout(None):
        result = assess(sample)
        assert result["M"] == (True, D(".99"), D(5940)/STEPS, 30, (7, 9, 12))
        assert result["E"][:2] == (True, D(".995"))
        unequal = log.replace("SETUP K 30.", "SETUP K 35.").replace("SETUP E 30.", "SETUP E 40.")
        paired = assess(dict(sample, trial=unequal))
        assert paired["M"][3] == 35 and paired["E"][3] == 40
        cold = log.replace("SENSOR 2 0 855 75", "SENSOR 2 0 855 73")
        assert not any(row[0] for row in assess(dict(sample, trial=cold)).values())
        slow = log.replace("TIMED 7 E 5970.000000 5970.", "TIMED 7 E 5970.000000 5971.")
        changed = assess(dict(sample, trial=slow))
        assert changed["M"][0] and not changed["E"][0]
        for change in broken:
            try:
                assess(dict(sample, **change))
            except ValueError:
                continue
            raise AssertionError("accepted damaged signed record "+str(list(change)))
    print("Signed middle timing controls passed, damaged receipts rejected", len(broken))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable signed receipt checks")
    self_test()
