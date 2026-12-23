"""Validate matched K and eight-column T4 intervals including all cold restarts."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
import re

import gfn_discovery_signed_middle_receipt as connected
from gfn_discovery_signed_middle_receipt import SCORED, SHAPE, STEPS, TRIPLES


ORDERS = ("KR", "RK", "KR", "RK", "RK", "KR", "KR", "RK")
SUCCESS = "PASS RESIDENT"


def registers(build):
    """R uses K's columns, middle, carry and root bank. Only its two pipelines differ."""
    control = connected.transform_registers(build, "folded")
    symbols = [f"_ZN8resident8pipelineILi{factor}EEEvPjPKN16folded_transform4BankEPKtPKhPh"
               for factor in (1, 3)]
    names = re.findall(r"Function properties for (_ZN8resident8pipeline\w+)", build)
    if sorted(names) != symbols:
        raise ValueError("wrong resident pipeline symbols")
    resident = []
    for name in symbols:
        pattern = (rf"Function properties for {name}\n"
                   r"\s*0 bytes stack frame, 0 bytes spill stores, 0 bytes spill loads\n"
                   r"[^\n]*Used (\d+) registers\b([^\n]*)")
        (value, details), = re.findall(pattern, build)
        regs = int(value)
        # At 512 threads and 65,536 dynamic shared bytes, exactly one block
        # fits only if the static allocation is zero and each lane needs <=128.
        static = re.findall(r"(\d+) bytes smem\b", details)
        if not 0 < regs <= 128 or static not in ([], ["0"]):
            raise ValueError("invalid resident resources for "+name)
        resident.append(regs)
    return {"K": control, "R": resident}


def read(report):
    return connected.read(report, orders=ORDERS, success=SUCCESS, registers=registers)


def assess(report):
    rows, boundaries, sensors, setup = read(report)
    result = connected.assess_rows(rows, boundaries, sensors, setup, orders=ORDERS)
    totals = {}
    for arm in "KR":
        gpu = sum(rows[r, arm][0] for r in SCORED)
        host = sum(rows[r, arm][1] for r in SCORED)
        inclusive = host + sum(sum(boundaries[r, arm]) for r in SCORED)
        totals[arm] = inclusive
        print(arm, "GPU, host, host with redraw, export and restore ms",
              gpu, host, inclusive, "GPU ms/step", round(gpu/(len(SCORED)*STEPS), 9))
    print("Host saving with boundaries %", round(100*(1-totals["R"]/totals["K"]), 6))
    return result


def fixture():
    """A synthetic T4 pair at the exact 0.5% timing threshold."""
    build = []

    def entry(name, regs, shared):
        build.extend([f"Function properties for _ZN{name}",
                      "  0 bytes stack frame, 0 bytes spill stores, 0 bytes spill loads",
                      f"  Used {regs} registers, {shared} bytes smem"])

    for symbol, _, shared, _ in connected.PARITY:
        if "GLOBAL" in symbol:
            symbol = "1_GLOBAL__N__1_gfn_discovery_match_trial_cu_17compareEPKjS1_S1_PKhS3_S3_Pj"
        entry(symbol, 64, shared)
        if "parity_" in symbol:
            entry(symbol.replace("parity_", "folded_"), 64, shared)
    for factor, regs in ((1, 127), (3, 128)):
        entry(f"8resident8pipelineILi{factor}EEEvPjPKN16folded_transform4BankEPKtPKhPh", regs, 0)

    lines = ["DEVICE Tesla T4 7.5 40 1", "PARITY KERNEL 1 64 65536 1", "PARITY KERNEL 3 64 65536 1",
             "WITNESS 1212 1", "WARM 0 15E064A8 3", "WITNESS 1220 0", "WARM 1 15E064A8 3",
             f"CHAIN START 15E064A8 28 {SHAPE} 7",
             "SETUP K 30.000000", "KERNEL K 1 64 65536 1", "KERNEL K 3 64 65536 1",
             "SETUP R 40.000000", "KERNEL R 1 127 65536 1", "KERNEL R 3 128 65536 1"]
    for start, end in ((1, 28), (29, 1612), (1613, 3196), (3197, 4780), (4781, 6364)):
        lines.append(f"REFERENCE {start} {end} 1000.000000")
    now = 0
    for r, order in enumerate(ORDERS):
        end = 28+STEPS*(1+r//2)
        lines.append(f"BEGIN {r} {end-STEPS+1} 1584 {TRIPLES[r//2]} 8.000000 4.000000")
        for slot, arm in enumerate(order):
            duration = 6000 if arm == "K" else 5970
            lines.extend([f"SENSOR {r} {slot} 855 75",
                          f"TIMED {r} {arm} {duration:.6f} {duration:.6f} {now+duration/2:.6f}",
                          f"BOUNDARY {r} {arm} 7.000000 9.000000"])
            now += duration+100
        lines.extend([f"SENSOR {r} 2 855 75", f"MATCH {r} {end} {SHAPE}"])
        if r in (1, 3, 5):
            lines.append(f"RESTART {r} {end}")
    lines.append("VERIFIED WARM 28 2")
    for r in range(8):
        lines.append(f"VERIFIED {r} {28+STEPS*(1+r//2)} LIVE+COLD {SHAPE}")
    return dict(trial="\n".join([*lines, SUCCESS]), trial_seconds=120, trial_stderr="",
                build_stderr="\n".join(build))


def self_test():
    sample = fixture()
    log, build = sample["trial"], sample["build_stderr"]
    broken = [dict(trial_seconds=100), dict(trial_seconds=661), dict(trial_stderr="error"),
              dict(build_stderr=build.replace("Used 128 registers", "Used 129 registers"),
                   trial=log.replace("KERNEL R 3 128", "KERNEL R 3 129"))]
    common, resident = build.split("Function properties for _ZN8resident", 1)
    prefix = common+"Function properties for _ZN8resident"
    for old, new in (("16folded_transform", "14pair_transform"), ("ILi3", "ILi1"),
                     ("0 bytes stack", "4 bytes stack"), ("0 bytes spill stores", "4 bytes spill stores"),
                     ("0 bytes spill loads", "4 bytes spill loads"), ("0 bytes smem", "4 bytes smem")):
        assert old in resident
        broken.append(dict(build_stderr=prefix+resident.replace(old, new, 1)))
    for old, new in (("KERNEL R 1 127", "KERNEL R 1 128"), ("65536 1\nREFERENCE", "65536 2\nREFERENCE"),
                     ("127 65536", "127 32768"), ("REFERENCE 1613", "REFERENCE 1612"),
                     ("1584 812", "1584 801"), ("SENSOR 7 2", "SENSOR 7 3"),
                     ("TIMED 3 R", "TIMED 3 K"), ("3000.000000", "2800.000000"),
                     ("6000.000000", "5200.000000"), ("9.000000", "NaN"),
                     ("BOUNDARY 0 K 7.", "BOUNDARY 0 K 93."),
                     ("MATCH 4 4780", "MATCH 4 4779"), ("RESTART 5", "RESTART 6"),
                     ("VERIFIED 6 6364", "VERIFIED 6 4780"), (SUCCESS, SUCCESS+"\ntrailing")):
        assert old in log
        broken.append(dict(trial=log.replace(old, new, 1)))

    def result(trial):
        return assess(dict(sample, trial=trial))["R"]

    with redirect_stdout(None), localcontext() as context:
        context.prec = 60
        rows, boundaries, sensors, _ = read(sample)
        assert len(rows) == len(boundaries) == 2*len(ORDERS) and len(sensors) == 3*len(SCORED)
        assert result(log) == (True, D(".995"), D(5970)/STEPS, 40, (7, 9, 12))
        assert result(log.replace("SETUP K 30.", "SETUP K 45."))[3] == 45
        assert result(log.replace("SENSOR 1 0 855 75", "SENSOR 1 0 855 73"))[0]
        assert not result(log.replace("SENSOR 2 0 855 75", "SENSOR 2 0 855 73"))[0]
        assert not result(log.replace("TIMED 7 R 5970.000000 5970.", "TIMED 7 R 5970.000000 5971."))[0]
        first, last = log.split("BEGIN 5 ")
        drift = last.replace("6000.000000 6000.", "5800.000000 5800.")
        drift = drift.replace("5970.000000 5970.", "5770.000000 5770.")
        assert not result(first+"BEGIN 5 "+drift)[0]
        for change in broken:
            try:
                assess(dict(sample, **change))
            except ValueError:
                continue
            raise AssertionError("accepted damaged resident record "+str(list(change)))
    print("Resident timing controls passed, damaged receipts rejected", len(broken))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable resident receipt checks")
    self_test()
