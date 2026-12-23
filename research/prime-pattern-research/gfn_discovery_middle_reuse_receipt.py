"""Validate the K, shared-negate and shared-both middle transform comparison."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
import re

from gfn_discovery_resident_price import evaluate
import gfn_discovery_signed_middle_receipt as connected
from gfn_discovery_signed_middle_receipt import SCORED, STEPS


ORDERS = ("KBN", "NBK", "KNB", "BNK", "NBK", "KBN", "BKN", "NKB")
SUCCESS = "PASS MIDDLE REUSE"
SYMBOLS = {
    "N": "_ZN15reuse_transform6detail6negateEPjPKN16folded_transform4BankE",
    "B": "_ZN15reuse_transform6detail4bothEPjPKN16folded_transform4BankE",
}


def registers(build):
    """All three arms use the same two folded pipelines and the same root bank."""
    control = connected.transform_registers(build, "folded")
    names = re.findall(r"Function properties for (_ZN15reuse_transform\w+)", build)
    if sorted(names) != sorted(SYMBOLS.values()):
        raise ValueError("wrong reuse middle entry points")
    # Apply the existing 256-thread, 17,408-byte, three-block middle check
    # separately to each replacement, including stack and spill counters.
    middle = "_ZN16parity_transform6detail6middleEPjPKNS_4BankE"
    others = build.replace(middle, "unused_middle")
    for name in names:
        connected.native(others.replace(name, middle))
    return {arm: control for arm in "KNB"}


def read(report):
    return connected.read(report, orders=ORDERS, success=SUCCESS, registers=registers)


def pooled(rows, boundaries):
    """Charge the common draw and refresh once per arm on each scored interval."""
    totals = {}
    for arm in "KNB":
        gpu = sum(rows[r, arm][0] for r in SCORED)
        host = sum(rows[r, arm][1] for r in SCORED)
        inclusive = host + sum(sum(boundaries[r, arm]) for r in SCORED)
        totals[arm] = gpu, host, inclusive
    return totals


def assess(report):
    with localcontext() as context:
        context.prec = 60
        rows, boundaries, sensors, setup = read(report)
        result = connected.assess_rows(rows, boundaries, sensors, setup, orders=ORDERS)
        totals = pooled(rows, boundaries)
        for arm, (gpu, host, inclusive) in totals.items():
            print(arm, "GPU, host, host with redraw, export and restore ms",
                  gpu, host, inclusive, "GPU ms/step", round(gpu/(len(SCORED)*STEPS), 9))
            if arm != "K":
                print(arm, "host saving with boundaries %", round(100*(1-inclusive/totals["K"][2]), 6))
        return result


def fixture():
    """Reuse the connected trial's chronology, changing only the arms and native entries."""
    sample = connected.fixture()
    labels = {"M": "N", "E": "B"}
    trial = re.sub(r"\b[ME]\b", lambda match: labels[match[0]], sample["trial"])
    sample["trial"] = trial.replace(connected.SUCCESS, SUCCESS)
    header = "Function properties for "
    entries = [entry.rstrip() for entry in sample["build_stderr"].split(header)[1:]
               if not re.match(r"_ZN(?:11|16)(?:middle|signed)_", entry)]
    for arm, count in (("N", 79), ("B", 80)):
        entries.append(f"{SYMBOLS[arm]}\n"
                       "  0 bytes stack frame, 0 bytes spill stores, 0 bytes spill loads\n"
                       f"  Used {count} registers, 17408 bytes smem")
    sample["build_stderr"] = "\n".join(header+entry for entry in entries)
    return sample


def self_test():
    sample = fixture()
    trial, build = sample["trial"], sample["build_stderr"]
    broken = [dict(trial_seconds=140), dict(trial_seconds=661), dict(trial_stderr="error"),
              dict(build_stderr=build.replace("folded_ring", "other_ring"))]
    for arm, name in SYMBOLS.items():
        before, after = build.split(name)
        broken.append(dict(build_stderr=before+name.replace("folded_", "parity_")+after))
        broken.append(dict(build_stderr=build+"\nFunction properties for "+name))
        count = 79 if arm == "N" else 80
        for old, new in (("0 bytes stack", "4 bytes stack"), ("0 bytes spill stores", "4 bytes spill stores"),
                         ("0 bytes spill loads", "4 bytes spill loads"), ("17408 bytes smem", "16384 bytes smem"),
                         (f"Used {count} registers", "Used 81 registers")):
            assert old in after
            broken.append(dict(build_stderr=before+name+after.replace(old, new, 1)))
    for old, new in (("KERNEL B 1 64", "KERNEL B 1 63"), ("KERNEL N 3 64", "KERNEL N 3 65"),
                     ("REFERENCE 1613", "REFERENCE 1612"), ("1584 812", "1584 801"),
                     ("SENSOR 7 3", "SENSOR 7 2"), ("TIMED 3 B", "TIMED 3 N"),
                     ("3000.000000", "2800.000000"), ("6000.000000", "5200.000000"),
                     ("BOUNDARY 0 K 7.", "BOUNDARY 0 K 93."), ("MATCH 4 4780", "MATCH 4 4779"),
                     ("RESTART 5", "RESTART 6"), ("VERIFIED 6 6364", "VERIFIED 6 4780"),
                     (SUCCESS, SUCCESS+"\ntrailing")):
        assert old in trial
        broken.append(dict(trial=trial.replace(old, new, 1)))

    with redirect_stdout(None), localcontext() as context:
        context.prec = 60
        rows, boundaries, sensors, _ = read(sample)
        assert len(rows) == len(boundaries) == 24 and len(sensors) == 24
        assert pooled(rows, boundaries) == {"K": (36000, 36000, 36168), "N": (35640, 35640, 35808),
                                            "B": (35820, 35820, 35988)}
        scores = assess(sample)
        assert scores["N"] == (True, D(".99"), D(5940)/STEPS, 30, (7, 9, 12))
        assert scores["B"] == (True, D(".995"), D(5970)/STEPS, 30, (7, 9, 12))
        assert all(evaluate(*prices) for _, *prices in scores.values())
        unequal = trial.replace("SETUP K 30.", "SETUP K 35.").replace("SETUP B 30.", "SETUP B 40.")
        paired = assess(dict(sample, trial=unequal))
        assert paired["N"][3] == 35 and paired["B"][3] == 40
        cold = trial.replace("SENSOR 2 0 855 75", "SENSOR 2 0 855 73")
        assert not any(data[0] for data in assess(dict(sample, trial=cold)).values())
        slow = trial.replace("TIMED 7 B 5970.000000 5970.", "TIMED 7 B 5970.000000 5971.")
        changed = assess(dict(sample, trial=slow))
        assert changed["N"][0] and not changed["B"][0]
        # A high publication peak on B can erase its price saving even
        # when both interval clocks qualify. N pays only its paired peaks.
        expensive = trial.replace("BOUNDARY 7 B 7.", "BOUNDARY 7 B 70.")
        charges = assess(dict(sample, trial=expensive))
        assert charges["B"][0] and not evaluate(*charges["B"][1:])
        assert charges["N"] == scores["N"]
        for change in broken:
            try:
                assess(dict(sample, **change))
            except ValueError:
                continue
            raise AssertionError("accepted damaged reuse record "+str(list(change)))
    print("Middle reuse timing and pricing controls passed, damaged receipts rejected", len(broken))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable middle reuse receipt checks")
    self_test()
