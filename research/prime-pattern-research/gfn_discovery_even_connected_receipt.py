"""Replay two connected d=484 paths for K and the single-dot carry."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext

import gfn_discovery_even_receipt as even
import gfn_discovery_signed_middle_receipt as connected
from gfn_discovery_signed_middle_receipt import SCORED, SHAPE, STEPS, TRIPLES


ORDERS = ("KB", "BK", "KB", "BK", "BK", "KB", "KB", "BK")
SUCCESS = "PASS EVEN CONNECTED"


def read(report):
    """Validate both paths and translate shared clock records to the connected reader."""
    if not __debug__:
        raise RuntimeError("enable connected receipt checks")
    if type(report.get("trial_seconds")) not in (int, float, D):
        raise ValueError("invalid trial duration")
    if not all(isinstance(report.get(k), str) for k in ("trial", "build_stderr")):
        raise ValueError("missing build or trial output")
    build = report["build_stderr"]
    even.check_build(build)
    regs = {"K": connected.native(build), "B": connected.transform_registers(build, "folded")}
    lines = report["trial"].removesuffix("\n").split("\n")
    if len(lines) < 20 or lines[0] != "EVEN 484 K 1 B 1 15" or lines[5:10] != even.warmup(484):
        raise ValueError("wrong connected trial or warmup")
    if any(not line.isascii() or not line.isprintable() for line in lines):
        raise ValueError("invalid trial characters")
    for i, count in enumerate(regs["B"]):
        if lines[11+i] != f"SKIPPED KERNEL {2*i+1} {count} 65536 1":
            raise ValueError("wrong single-dot kernel resources")
        if lines[13+i] not in (f"WARM B {i} 28 0", f"WARM B {i} 28 1"):
            raise ValueError("invalid warm-image diagnostic")

    # The K warm-up and measured K use the same bank. The connected reader
    # checks its two PARITY KERNEL lines before the recorded witnesses.
    legacy = lines[1:4]+lines[5:10]
    for arm, index in (("K", 4), ("B", 10)):
        legacy.append(lines[index])
        for factor, count in zip((1, 3), regs[arm], strict=True):
            legacy.append(f"KERNEL {arm} {factor} {count} 65536 1")
    legacy.extend(lines[15:20])
    records = iter(lines[20:])
    scales, redraw, preparation, timed = {}, {}, {}, {}

    def expect(label):
        if next(records, None) != label:
            raise ValueError("missing or incorrect "+label)

    for r, order in enumerate(ORDERS):
        start = 29 + r//2*STEPS
        if r >= 2:
            expect(f"RESTART {r-2} {start-1}")
            # The shared parser tracks a single restart marker per depth.
            if r % 2 == 0:
                legacy.append(f"RESTART {r-1} {start-1}")
        begin = f"BEGIN {r} {start} {STEPS} {TRIPLES[r//2]}"
        generation, k, b = even.times(next(records, ""), begin, 3)
        redraw[r, "K"], redraw[r, "B"] = generation+k, generation+b
        preparation[r] = generation+k+b
        legacy.append(f"{begin} {generation} {max(k,b)}")
        for arm in order:
            legacy.append(next(records, ""))  # SENSOR
            timed[r, arm] = next(records, "")
            legacy.append(timed[r, arm])
            if arm == "B":
                scales[r] = even.times(next(records, ""), f"SCALE {r}", 2)
            legacy.append(next(records, ""))  # BOUNDARY
        legacy.append(next(records, ""))  # Closing sensor
        end = start+STEPS-1
        expect(f"SAVED {r} {end} KB {SHAPE}")
        # MATCH marks the offset only. Each representation has its own
        # live and restored reference checks below, independent of raw equality.
        legacy.append(f"MATCH {r} {end} {SHAPE}")
    expect("VERIFIED WARM 28 4")
    legacy.append("VERIFIED WARM 28 2")
    for r in range(len(ORDERS)):
        end = 28+(r//2+1)*STEPS
        for arm in "KB":
            expect(f"VERIFIED {r} {end} {arm} LIVE+COLD {SHAPE}")
        legacy.append(f"VERIFIED {r} {end} LIVE+COLD {SHAPE}")
    expect(SUCCESS)
    if next(records, None) is not None:
        raise ValueError("unexpected trailing records")
    legacy.append(SUCCESS)

    rows, bounds, sensors, setup = connected.read(
        dict(report, trial="\n".join(legacy)), orders=ORDERS, success=SUCCESS, registers=lambda _: regs)
    if any(sum(scales[r]) >= rows[r, "B"][0] for r in scales):
        raise ValueError("scale events exceed full GPU time")
    # Both refreshes execute serially on the host. Only the appropriate
    # arm's share is payable when pricing a single production interval.
    midpoint = {key: D(line.split()[-1]) for key, line in timed.items()}
    finish = D(0)
    for r, order in enumerate(ORDERS):
        first, last = (r, order[0]), (r, order[1])
        start = midpoint[first]-rows[first][1]/2
        if r == 0 and abs(start) > D(".000001"):
            raise ValueError("initial steady clock offset")
        if r and start < finish+preparation[r]-D(".000005"):
            raise ValueError("insufficient time for both refreshes")
        finish = midpoint[last]+rows[last][1]/2+sum(bounds[last][:2])
    before = sum(setup.values()) + sum(D(line.split()[-1]) for line in lines[15:20])
    if before+preparation[0]+finish > 1000*D(str(report["trial_seconds"]))+D(".00001"):
        raise ValueError("elapsed work exceeds trial duration")
    boundaries = {key: (export, restore, redraw[key]) for key, (export, restore, _) in bounds.items()}
    return rows, boundaries, sensors, setup, scales


def assess(report):
    """Use the worst clock and path ratio, charging both root banks."""
    with localcontext() as context:
        context.prec = 60
        rows, boundaries, sensors, setup, scales = read(report)
        clocks, temps = zip(*sensors, strict=True)
        print("36 reference checks. Scored MHz and °C", min(clocks), max(clocks), min(temps), max(temps))
        print("Forward and reverse conversion totals ms",
              *(sum(scales[r][side] for r in SCORED) for side in (0, 1)))
        eligible, worst, peak, both, peaks = connected.score(
            "B", rows, boundaries, min(temps) >= 74, sum(setup.values()), orders=ORDERS)
        for clock, label in enumerate(("GPU", "host")):
            ratios = []
            for path in (0, 1):
                k, b = (sum(rows[r, arm][clock] for r in SCORED if r % 2 == path) for arm in "KB")
                ratios.append(b/k)
            worst = max(worst, *ratios)
            print(label, "savings % on paths 0 and 1", *(round(100*(1-x), 6) for x in ratios))
        k, b = (sum(rows[r, arm][1]+sum(boundaries[r, arm]) for r in SCORED) for arm in "KB")
        eligible &= worst < 1 and b < k
        print("Host K/B including redraw, export, restore ms and saving %", k, b, round(100*(1-b/k), 6))
        print("Connected eligible and worst ratio", eligible, round(worst, 10))
        return eligible, worst, peak, both, peaks


def fixture():
    """Two draws per depth, with different refresh charges at the 0.5% threshold."""
    from types import SimpleNamespace

    pilot = even.fixture(SimpleNamespace(identity={"multiplier": 484}, success="PASS EVEN CARRY"))
    original = pilot["trial"].splitlines()
    lines = original[:10]+original[13:18]
    for start, end in ((1, 28), (29, 1612), (1613, 3196), (3197, 4780), (4781, 6364)):
        lines.append(f"REFERENCE {start} {end} 1000.000000")
    now = 0
    for r, order in enumerate(ORDERS):
        end = 28+(1+r//2)*STEPS
        if r >= 2:
            lines.append(f"RESTART {r-2} {end-STEPS}")
        lines.append(f"BEGIN {r} {end-STEPS+1} 1584 {TRIPLES[r//2]} 8.000000 4.000000 5.000000")
        for slot, arm in enumerate(order):
            duration = 6000 if arm == "K" else 5970
            lines.append(f"SENSOR {r} {slot} 855 75")
            lines.append(f"TIMED {r} {arm} {duration:.6f} {duration:.6f} {now+duration/2:.6f}")
            if arm == "B":
                lines.append(f"SCALE {r} 1.000000 1.500000")
            lines.append(f"BOUNDARY {r} {arm} 7.000000 9.000000")
            now += duration+100
        lines.extend([f"SENSOR {r} 2 855 75", f"SAVED {r} {end} KB {SHAPE}"])
    lines.append("VERIFIED WARM 28 4")
    for r in range(len(ORDERS)):
        for arm in "KB":
            lines.append(f"VERIFIED {r} {28+(1+r//2)*STEPS} {arm} LIVE+COLD {SHAPE}")
    return dict(trial="\n".join([*lines, SUCCESS]), trial_seconds=120,
                trial_stderr="", build_stderr=pilot["build_stderr"])


def self_test():
    if not __debug__:
        raise RuntimeError("enable synthetic controls")
    sample = fixture()
    log, build = sample["trial"], sample["build_stderr"]
    broken = [dict(trial_seconds=102), dict(trial_seconds=661), dict(trial_stderr="error"),
              dict(trial_seconds=float("nan")), dict(build_stderr=build+build)]
    for old, new in (("folded_ring", "parity_ring"), ("folded_exit", "direct_exit"),
                     ("folded_transform", "parity_transform"), (even.CONVERSIONS[0], even.CONVERSIONS[1]),
                     ("Used 22 registers", "Used 256 registers")):
        assert old in build
        broken.append(dict(build_stderr=build.replace(old, new, 1)))
    for old, new in (
        ("K 1 B 1 15", "K 1 B 1 16"), ("PARITY KERNEL 1 64", "PARITY KERNEL 1 63"),
        ("SKIPPED KERNEL 3 64", "SKIPPED KERNEL 3 63"), ("SKIPPED KERNEL 3", "KERNEL B 3"),
        ("SETUP K 3.", "SETUP K 0."), ("SETUP B", "SETUP K"), ("WITNESS 1212 1", "WITNESS 1212 0"),
        ("WARM B 1 28 0", "WARM B 1 28 2"), ("REFERENCE 1613", "REFERENCE 1612"),
        ("1584 812", "1584 801"), ("8.000000 4.000000 5.", "8.000000 0.000000 5."),
        ("8.000000 4.000000 5.", "8.000000 4.000000 0."), ("SENSOR 7 2", "SENSOR 7 1"),
        ("812 8.000000 4.000000 5.", "812 8.000000 40.000000 50."),
        ("3000.000000", "3001.000000"),
        ("TIMED 2 K", "TIMED 2 B"), ("3000.000000", "2800.000000"),
        ("SCALE 0 1.000000 1.500000\n", ""), ("SCALE 1", "SCALE 2"),
        ("SCALE 3 1.", "SCALE 3 0."), ("SCALE 7 1.", "SCALE 7 5969."),
        ("BOUNDARY 0 K 7.", "BOUNDARY 0 K 93."), ("SAVED 3 3196 KB", "SAVED 3 3196 K"),
        ("RESTART 0 1612", "RESTART 1 1612"), ("RESTART 3 3196\n", ""),
        ("VERIFIED WARM 28 4", "VERIFIED WARM 28 2"), ("VERIFIED 0 1612 B", "VERIFIED 0 1612 K"),
        ("VERIFIED 7 6364 K", "VERIFIED 7 6363 K"), ("LIVE+COLD", "LIVE"),
        (SUCCESS, SUCCESS+"\nextra"),
    ):
        assert old in log
        broken.append(dict(trial=log.replace(old, new, 1)))

    def result(text):
        return assess(dict(sample, trial=text))

    with redirect_stdout(None), localcontext() as context:
        context.prec = 60
        assert result(log) == (True, D(".995"), D(5970)/STEPS, 5, (7, 9, 13))
        assert result(log.replace("SETUP K 3.", "SETUP K 5."))[3] == 7
        assert not result(log.replace("SENSOR 2 0 855 75", "SENSOR 2 0 855 73"))[0]
        assert not result(log.replace("TIMED 7 B 5970.000000 5970.", "TIMED 7 B 5970.000000 5971."))[0]
        # Extra B refresh cost exactly consumes the 30 ms advantage.
        assert not result(log.replace("4.000000 5.000000", "4.000000 34.000000"))[0]
        # All original groups save and five pairs win. Path zero alone
        # sets the price, then loses when its first host interval slips.
        skew = log
        for r, gain in zip(SCORED, (-3, 100, 7, 56, 7, 60), strict=True):
            skew = skew.replace(f"TIMED {r} B 5970.000000 5970.", f"TIMED {r} B 5970.000000 {6000-gain}.")
        assert result(skew)[:2] == (True, D(17989)/18000)
        loss = skew.replace("TIMED 2 B 5970.000000 6003.", "TIMED 2 B 5970.000000 6018.")
        assert result(loss)[:2] == (False, D(18004)/18000)
        for change in broken:
            try:
                assess(dict(sample, **change))
            except ValueError:
                continue
            raise AssertionError("accepted damaged connected receipt "+str(list(change)))
    print("Connected clock, path and fee controls passed. Damaged reports rejected", len(broken))


if __name__ == "__main__":
    self_test()
