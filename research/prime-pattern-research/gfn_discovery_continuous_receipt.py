"""Replay the uninterrupted trajectory, validate all evidence and stress its costs."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from hashlib import sha256
import json
import re

import gmpy2 as mp

from gfn_discovery_continuous_t4 import HEAD, HEADER, PREFIX, Trial
from gfn_discovery_match_receipt import native
from gfn_discovery_ordinary import BASE
import gfn_t4


MANIFEST = "7fa3974f55a315f6c54805e2d3a65a3d1a81cee1367495b1c494675a47d6af1b"
ORDER = "SFFS"
TRIPLES = (799, 791, 810)


def check_prefix(header):
    recorded, = re.findall(r'constexpr char exponent_bits\[\] = "([01]+)";', header)
    assert len(recorded) == HEAD and sha256(recorded.encode()).hexdigest() == PREFIX
    divisor = 2*(BASE//538)**2*269**5
    for rounding in (mp.RoundDown, mp.RoundUp):
        with mp.context(precision=HEAD+192, round=rounding):
            exponent = mp.mpfr(BASE)**(1 << 21)/divisor
            mantissa, shift = exponent.as_mantissa_exp()
            width = mantissa.bit_length()
            assert width+shift == 332_716_830
            assert recorded == bin(int(mantissa) >> (width-HEAD))[2:]
    assert int(recorded[:29], 2) == 0x1999FB1F
    assert tuple(recorded[i:i+1584].count("1") for i in range(29, HEAD, 1584)) == TRIPLES


def parse(output, regs):
    lines = iter(output.splitlines())

    def expect(text):
        if next(lines, None) != text:
            raise ValueError("missing or incorrect " + text)

    def values(prefix, count, pattern=r"[0-9]{1,6}\.[0-9]{6}"):
        line = next(lines, "")
        fields = line.removeprefix(prefix + " ").split(" ")
        if not line.startswith(prefix + " ") or len(fields) != count:
            raise ValueError("invalid record for " + prefix)
        if not all(re.fullmatch(pattern, field) and D(field) > 0 for field in fields):
            raise ValueError("invalid values for " + prefix)
        return tuple(map(D, fields))

    expect("DEVICE Tesla T4 7.5 40 1")
    for a, registers in zip((1, 3), regs, strict=True):
        expect(f"PARITY KERNEL {a} {registers} 65536 1")
    for phase in range(2):
        expect(f"WITNESS {3284+8*phase} {1-phase}")
        expect(f"WARM {phase} 1999FB1F 3")
    expect("CHAIN START 1999FB1F 28 23068672 2097152 7")
    reference = [values(f"REFERENCE {b} {28+1584*b}", 1)[0] for b in range(4)]
    readings, sensors, peaks, pieces = [], [], [], []
    for index, arm in enumerate(ORDER):
        if index % 2 == 0:
            generate = [values(f"GENERATE {index//2} {b}", 1)[0] for b in range(3)]
        sensors.append(values(f"SENSOR {index} 0", 2, r"[0-9]{1,4}"))
        entry, = values(f"ENTRY {index}", 1)
        event_times, host_times, exports, draws, snapshots = [], [], [entry], [], []
        for b, triples in enumerate(TRIPLES):
            key = f"STEPS {index} {b} {arm} {29+b*1584} {triples}"
            gpu, wall, *chunks = values(key, 6 if arm == "S" else 2)
            if wall < gpu*D(".98"):
                raise ValueError("event and host interval disagree")
            if chunks:
                if abs(sum(chunks)-gpu) > D(".1"):
                    raise ValueError("396-step events disagree with complete interval")
                pieces.extend(chunks)
            event_times.append(gpu)
            host_times.append(wall)
            refresh, export, save = values(f"BOUNDARY {index} {b}", 3)
            draws.append(refresh + generate[b])
            exports.append(export)
            snapshots.append(save)
            sensors.append(values(f"SENSOR {index} {b+1}", 2, r"[0-9]{1,4}"))
        cold, = values(f"COLD {index}", 1)
        peaks.append((max(exports), cold, max(draws)))
        readings.append((event_times, host_times, sum(exports)+sum(draws)+cold, sum(snapshots)))
    for pair in range(2):
        expect(f"CHECK WARM {pair} 2097152")
        for b in range(3):
            expect(f"CHECK PAIR {pair} {b} {1612+1584*b} 23068672 2097152")
    for index in range(4):
        expect(f"CHECK COLD {index} 2097152")
    expect(Trial.success)
    if next(lines, None) is not None:
        raise ValueError("trailing records")
    return reference, readings, sensors, peaks, pieces


def evaluate(parsed):
    reference, readings, sensors, peaks, pieces = parsed
    print("Ordinary trajectory ms", *reference)
    clocks, temperatures = zip(*sensors, strict=True)
    print("Clock MHz and temperature ranges", min(clocks), max(clocks),
          min(temperatures), max(temperatures))
    for i, (events, walls, checks, saves) in enumerate(readings):
        print(i, ORDER[i], "event/step, wall/step, checks, copies ms",
              round(sum(events)/4752, 9), round(sum(walls)/4752, 9), checks, saves)
        print("Interval ms/step", *(round(n/1584, 9) for n in events))
        print("Export, cold, redraw peaks", *peaks[i])
    wins = True
    stable = min(temperatures) >= 74
    for column, label in enumerate(("GPU", "wall")):
        totals = [sum(row[column]) for row in readings]
        pooled = 1-(totals[1]+totals[2])/(totals[0]+totals[3])
        pairs = (1-totals[1]/totals[0], 1-totals[2]/totals[3])
        drift = (abs(totals[3]/totals[0]-1), abs(totals[2]/totals[1]-1))
        print(label, "savings %, pooled, SF and FS", *(round(100*x, 7) for x in (pooled, *pairs)))
        print(label, "absolute drift S and F %", *(round(100*x, 7) for x in drift))
        wins &= min(pairs) > 0 and (column != 0 or pooled >= D(".01"))
        stable &= max(drift) <= D(".02")
    print("Hot and stable, fusion gate passed", stable, stable and wins)
    # Both timing orders pay generation for each table even though pairs share the draws.
    connected = [sum(host)+checks for _, host, checks, _ in readings]
    standard = (connected[0]+connected[3])/9504
    fused = (connected[1]+connected[2])/9504
    print("Including checks and generation, S and F ms/step, reduction %",
          round(standard, 9), round(fused, 9), round(100*(1-fused/standard), 7))
    boundary = tuple(map(max, zip(peaks[0], peaks[3], strict=True)))
    wall = max(max(readings[i][1]) for i in (0, 3))/1584
    short = max(pieces)/396
    print("Peak S 396-step event and 1584-step wall ms per step", short, wall)
    return max(short, wall), boundary, stable and wins


def replay_sensitivity(reference, costs):
    """Replace the windowed verification allowance only if this fallback costs more."""
    from gfn_discovery_ordinary_stress import CAP

    warm, *intervals = reference
    assert warm > 0 and len(intervals) == 3
    rate = max(intervals)/1584
    seconds = 8225 + D("1.10")*(332_824_911*rate/1000 + 3*D("23.362664"))
    extra = 164*max(D(0), seconds-D("2915382.957011"))/31_557_600
    print("Ordinary fallback peak ms/step, seconds per replay, extra T4-years",
          round(rate, 9), round(seconds, 6), round(extra, 6))
    for density, (_, _, adverse) in costs.items():
        total = adverse + extra
        print("Density, adverse with fallback T4-years, saving %, speedup", density,
              round(total, 6), round(100*(1-total/CAP), 6), round(CAP/total, 6))
    return extra


def verify(attempt):
    from mersenne_guarded_replay import RACE
    from gfn_discovery_continuous_cost import stress_cost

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
    print("Checks, build, trial, receipt, release seconds", len(receipt["meter_checks"]),
          report["build_seconds"], report["trial_seconds"], receipt["received"]-receipt["started"],
          receipt["released"]-receipt["started"])
    check_prefix((folder/"source"/HEADER).read_text())
    with localcontext() as context:
        context.prec = 60
        parsed = parse(report["trial"], native(report["build_stderr"]))
        mixed, peaks, _ = evaluate(parsed)
        costs = stress_cost(mixed, peaks)
        replay_sensitivity(parsed[0], costs)


def self_test():
    check_prefix(Trial.payload()[HEADER])
    lines = ["DEVICE Tesla T4 7.5 40 1", "PARITY KERNEL 1 62 65536 1",
             "PARITY KERNEL 3 63 65536 1", "WITNESS 3284 1", "WARM 0 1999FB1F 3",
             "WITNESS 3292 0", "WARM 1 1999FB1F 3", "CHAIN START 1999FB1F 28 23068672 2097152 7"]
    for i, end in enumerate((28, 1612, 3196, 4780)):
        lines.append(f"REFERENCE {i} {end} 1000.000000")
    for i, arm in enumerate("SFFS"):
        if i in (0, 2):
            for block in range(3):
                lines.append(f"GENERATE {i//2} {block} 15.000000")
        lines += [f"SENSOR {i} 0 630 77", f"ENTRY {i} 8.000000"]
        for block, offset in enumerate((29, 1613, 3197)):
            times = ("7920.000000 7921.000000"+" 1980.000000"*4
                     if arm == "S" else "7600.000000 7601.000000")
            lines += [f"STEPS {i} {block} {arm} {offset} {TRIPLES[block]} {times}",
                      f"BOUNDARY {i} {block} 4.000000 7.000000 1.000000",
                      f"SENSOR {i} {block+1} 600 77"]
        lines.append(f"COLD {i} 9.000000")
    for pair in (0, 1):
        lines.append(f"CHECK WARM {pair} 2097152")
        for block, end in enumerate((1612, 3196, 4780)):
            lines.append(f"CHECK PAIR {pair} {block} {end} 23068672 2097152")
    lines.extend(f"CHECK COLD {i} 2097152" for i in range(4))
    lines.append(Trial.success)
    output = "\n".join(lines)
    regs = (62, 63)
    with redirect_stdout(None):
        rate, peaks, passed = evaluate(parse(output, regs))
        assert passed and rate == D(7921)/1584 and peaks == (8, 9, 19)
        for control in (output.replace("600 77", "600 68"),
                        output.replace("7600.000000 7601", "8000.000000 8001")):
            assert not evaluate(parse(control, regs))[2]
        assert replay_sensitivity(list(map(D, (200000, 1000, 1000, 1000))), {}) == 0
        assert replay_sensitivity(list(map(D, (1000, 1000, 80000, 1000))), {}) > 75
    for old, new in (("799", "798"), ("1613", "1612"), ("3196", "3195"),
                     ("1980.000000", "1979.000000"), ("STEPS 1 0 F", "STEPS 1 0 S"),
                     ("7.000000", "nan"), ("9.000000", "0.000000"),
                     ("CHECK PAIR 1 2", "CHECK PAIR 0 2"), ("CHECK COLD", "AUDIT"),
                     (Trial.success, ""), (Trial.success, Trial.success+"\nmore")):
        assert old in output
        try:
            parse(output.replace(old, new, 1), regs)
        except ValueError:
            continue
        raise AssertionError("accepted altered trial record")
    print("Prefix, synthetic schedule, two timing rejections and eleven damaged records passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all checks")
    self_test()
