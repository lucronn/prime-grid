"""Check a matched T4 trial of K, compact K (B), and compact K deriving -q (N)."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
import re

import gfn_discovery_middle_reuse_receipt as reuse
from gfn_discovery_resident_price import evaluate
import gfn_discovery_signed_middle_receipt as connected


ORDERS = reuse.ORDERS
SUCCESS = "PASS COMPACT MIDDLE"
SYMBOLS = {
    "N": "_ZN15minus_transform6detail6middleEPjPKN16folded_transform4BankE",
    "B": "_ZN15plain_transform6detail6middleEPjPKN16folded_transform4BankE",
}


def registers(build):
    """Check both new middle entries and the common K pipelines and exits."""
    control = connected.transform_registers(build, "folded")
    names = re.findall(r"Function properties for (_ZN15(?:plain|minus)_transform\w+)", build)
    if sorted(names) != sorted(SYMBOLS.values()):
        raise ValueError("missing, duplicate or unexpected compact middle entry")
    for name in names:
        record = re.search(rf"Function properties for {name}\n"
                           r"\s*0 bytes stack frame, 0 bytes spill stores, 0 bytes spill loads\n"
                           r"[^\n]*Used (\d+) registers\b([^\n]*)", build)
        if not record or re.findall(r"(\d+) bytes smem\b", record[2]) != ["16384"]:
            raise ValueError("wrong shared memory or nonzero stack/spills for "+name)
        # Four 256-thread blocks fill all 1,024 threads and 64 KiB shared
        # memory. Registers are allocated in units of 256 per 32-lane warp.
        rounded = (int(record[1])+7)//8*8
        if rounded == 0 or 4*256*rounded > 65536:
            raise ValueError("insufficient four-block register capacity for "+name)
    return {arm: control for arm in "KNB"}


def read(report):
    return connected.read(report, orders=ORDERS, success=SUCCESS, registers=registers)


def assess(report):
    with localcontext() as context:
        context.prec = 60
        rows, boundaries, sensors, setup = read(report)
        scores = connected.assess_rows(rows, boundaries, sensors, setup, orders=ORDERS)
        totals = reuse.pooled(rows, boundaries)
        for arm, (gpu, host, inclusive) in totals.items():
            print(arm, "GPU, host, host with redraw, export and restore ms", gpu, host, inclusive,
                  "GPU ms/step", round(gpu/(len(connected.SCORED)*connected.STEPS), 9))
            if arm != "K":
                print(arm, "host saving with boundaries %", round(100*(1-inclusive/totals["K"][2]), 6))
        return scores


def fixture():
    sample = reuse.fixture()
    sample["trial"] = sample["trial"].replace(reuse.SUCCESS, SUCCESS)
    build = sample["build_stderr"]
    for arm, name in SYMBOLS.items():
        before, after = build.split(reuse.SYMBOLS[arm])
        after = re.sub(r"Used \d+ registers, 17408 bytes smem",
                       "Used 64 registers, used 1 barriers, 16384 bytes smem, 368 bytes cmem[0]",
                       after, count=1)
        build = before+name+after
    sample["build_stderr"] = build
    return sample


def self_test():
    sample = fixture()
    build, trial = sample["build_stderr"], sample["trial"]
    broken = [dict(trial_seconds=140), dict(trial_seconds=661), dict(trial_stderr="error"),
              dict(build_stderr=build.replace("folded_ring", "other_ring"))]
    for arm, name in SYMBOLS.items():
        before, after = build.split(name)
        broken.append(dict(build_stderr=before+reuse.SYMBOLS[arm]+after))
        broken.append(dict(build_stderr=before+name.replace("folded_", "parity_")+after))
        broken.append(dict(build_stderr=build+"\nFunction properties for "+name))
        for old, new in (("0 bytes stack", "4 bytes stack"), ("0 bytes spill stores", "4 bytes spill stores"),
                         ("0 bytes spill loads", "4 bytes spill loads"), ("16384 bytes smem", "17408 bytes smem"),
                         ("16384 bytes smem", "8192 bytes smem"), ("Used 64 registers", "Used 65 registers"),
                         ("Used 64 registers", "Used 0 registers")):
            assert old in after
            broken.append(dict(build_stderr=before+name+after.replace(old, new, 1)))
    for old, new in (("KERNEL B 1 64", "KERNEL B 1 63"), ("KERNEL N 3 64", "KERNEL N 3 65"),
                     ("REFERENCE 1613", "REFERENCE 1612"), ("1584 812", "1584 801"),
                     ("SENSOR 7 3", "SENSOR 7 2"), ("TIMED 3 B", "TIMED 3 N"),
                     ("3000.000000", "2800.000000"), ("6000.000000", "5200.000000"),
                     ("BOUNDARY 0 K 7.", "BOUNDARY 0 K 93."), ("MATCH 4 4780", "MATCH 4 4779"),
                     ("RESTART 5", "RESTART 6"), ("VERIFIED 6 6364", "VERIFIED 6 4780"),
                     (SUCCESS, reuse.SUCCESS), (SUCCESS, SUCCESS+"\ntrailing")):
        assert old in trial
        broken.append(dict(trial=trial.replace(old, new, 1)))

    with redirect_stdout(None), localcontext() as context:
        context.prec = 60
        rows, boundaries, sensors, _ = read(sample)
        assert len(rows) == len(boundaries) == len(sensors) == 24
        assert reuse.pooled(rows, boundaries) == {
            "K": (36000, 36000, 36168), "N": (35640, 35640, 35808), "B": (35820, 35820, 35988)}
        scores = assess(sample)
        assert scores["N"] == (True, D(".99"), D(5940)/connected.STEPS, 30, (7, 9, 12))
        assert scores["B"] == (True, D(".995"), D(5970)/connected.STEPS, 30, (7, 9, 12))
        assert all(evaluate(*prices) for _, *prices in scores.values())
        cold = trial.replace("SENSOR 2 0 855 75", "SENSOR 2 0 855 73")
        assert not any(row[0] for row in assess(dict(sample, trial=cold)).values())
        # B is exactly at the half-percent threshold. One extra nanosecond
        # on either clock must disqualify B alone.
        for pair in ("5970.000001 5970.000000", "5970.000000 5970.000001"):
            slow = trial.replace("TIMED 7 B 5970.000000 5970.000000", "TIMED 7 B "+pair)
            changed = assess(dict(sample, trial=slow))
            assert changed["N"] == scores["N"] and not changed["B"][0]
        expensive = trial.replace("BOUNDARY 7 B 7.", "BOUNDARY 7 B 70.")
        charges = assess(dict(sample, trial=expensive))
        assert charges["B"][0] and not evaluate(*charges["B"][1:])
        assert charges["N"] == scores["N"]
        for change in broken:
            try:
                assess(dict(sample, **change))
            except ValueError:
                continue
            raise AssertionError("accepted damaged compact receipt "+str(list(change)))
    print("Compact timing and pricing controls passed, damaged receipts rejected", len(broken))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable compact receipt checks")
    self_test()
