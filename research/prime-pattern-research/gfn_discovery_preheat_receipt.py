"""Check the connected preheat and price against all three T4 measurements."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
import re

import gfn_discovery_joint_receipt as joint
from gfn_discovery_preheat_t4 import Trial


MANIFEST = "7abb29d434cec79e03e76975ac2f61655468af75f67dbe4a76caed18dca9dd34"
PILOT = "a48dec32b49b4a28af9730f3938977cb"
COLD = "1d961654afbc453f9eb3b9c95bbeb4d7"


def read(report, trial=Trial):
    """Validate every extra record, then apply the original timing reader."""
    lines = report["trial"].splitlines()
    begin = lines.index("WARM K 1 28 1")+1
    if lines[begin-2] != "WARM K 0 28 1":
        raise ValueError("inconsistent warm images")
    elapsed = []
    temperatures = []

    def timed(line, label):
        match = re.fullmatch(label+r" ([0-9]{1,6}\.[0-9]{6})", line)
        if not match or D(match[1]) <= 0:
            raise ValueError("invalid duration for "+label)
        elapsed.append(D(match[1]))

    def sensor(line, index, slot):
        match = re.fullmatch(rf"SENSOR {index} {slot} ([0-9]+) ([0-9]+)", line)
        if not match or not 0 < int(match[1]) <= 3000 or not 0 < int(match[2]) <= 120:
            raise ValueError("invalid preheat sensor")
        temperatures.append(int(match[2]))

    if len(lines)<begin+29:
        raise ValueError("missing connected records")
    pos = begin
    for index, arm in enumerate("SKKS"):
        sensor(lines[pos], 16+index, 0)
        for block, triples in enumerate((800, 812, 801)):
            timed(lines[pos+1+block], f"PREHEAT {index} {arm} {29+1584*block} 1584 {triples}")
        sensor(lines[pos+4], 16+index, 1)
        pos += 5
    end = len(lines)-9
    cursor = end
    for step in (1612, 3196, 4780):
        if step > 1612:
            timed(lines[cursor], f"EXTEND {step-1583} {step}")
            cursor += 1
        kind = "LIVE+COLD" if step==4780 else "LIVE"
        for pair in range(2):
            if lines[cursor]!=f"VERIFIED {pair} {step} {kind} 23068672 2097152":
                raise ValueError("missing connected reference check")
            cursor += 1
    seconds = D(str(report["trial_seconds"]))
    if not seconds.is_finite() or seconds>trial.window or seconds*1000<=sum(elapsed):
        raise ValueError("unaccounted preheat time")
    scored = dict(report, trial="\n".join(lines[:begin]+lines[pos:end]+lines[cursor:]),
                  trial_seconds=seconds-sum(elapsed)/1000)
    parsed = joint.read(scored, trial)
    print("Connected unscored ms, temperatures, extra reference ms, extra GMP checks",
          sum(elapsed[:12]), temperatures, elapsed[12], elapsed[13], 8)
    return parsed


def verify(attempt):
    from gfn_discovery_joint_coverage import extra_years

    with localcontext() as context:
        context.prec = 60
        pilot = joint.load_report(joint.configuration(538), PILOT)
        cold = joint.load_report(joint.configuration(484), COLD)
        fresh = joint.load_report(Trial, attempt, expected_manifest=MANIFEST, parser=read)
        with redirect_stdout(None):
            first = joint.assess(538, pilot)
            second = joint.assess(484, cold)
            first_pass = joint.decide([first])
        third = joint.assess(484, fresh)
        results = [first, second, third]
        joint.interval_differences([pilot[0], cold[0], fresh[0]])
        with redirect_stdout(None):
            new_pass = joint.decide([third])
            paired_pass = joint.decide([first, third])
        rates = joint.price_inputs(results)
        price_pass = joint.price(*rates)
        passed = first_pass and new_pass and paired_pass and price_pass
        print("Original timing 538/484, new timing, new pass, paired pass, all-price, adoption",
              first[0], second[0], third[0], new_pass, paired_pass, price_pass, passed)
        if passed:
            for density, years in extra_years(*rates[:2]).items():
                print("Additional coverage only, density and years", density, round(years, 6))
        return passed


def synthetic():
    report = joint.synthetic(484)
    lines = report["trial"].splitlines()
    start = lines.index("WARM K 1 28 0")
    warm = ["WARM K 1 28 1"]
    for i, arm in enumerate("SKKS"):
        warm.extend([f"SENSOR {16+i} 0 855 70",
                     f"PREHEAT {i} {arm} 29 1584 800 6000.000000",
                     f"PREHEAT {i} {arm} 1613 1584 812 6000.000000",
                     f"PREHEAT {i} {arm} 3197 1584 801 6000.000000",
                     f"SENSOR {16+i} 1 690 76"])
    lines[start:start+1] = warm
    lines[-1:] = ["VERIFIED 0 1612 LIVE 23068672 2097152", "VERIFIED 1 1612 LIVE 23068672 2097152",
                  "EXTEND 1613 3196 67000.000000",
                  "VERIFIED 0 3196 LIVE 23068672 2097152", "VERIFIED 1 3196 LIVE 23068672 2097152",
                  "EXTEND 3197 4780 67000.000000",
                  "VERIFIED 0 4780 LIVE+COLD 23068672 2097152",
                  "VERIFIED 1 4780 LIVE+COLD 23068672 2097152", Trial.success]
    return dict(report, **Trial.identity, trial_seconds=600, trial="\n".join(lines))


def self_test():
    sample = synthetic()
    log = sample["trial"]
    bad = [dict(unscored_steps=19007), dict(trial_seconds=300), dict(trial_seconds=841)]
    for old, new in (("WARM K 1 28 1","WARM K 1 28 0"), ("SENSOR 16","SENSOR 15"),
                     ("PREHEAT 1 K","PREHEAT 1 S"), (" 812 ", " 800 "),
                     (" 3197 1584", " 3196 1584"), (" 6000.000000"," 0.000000"),
                     ("EXTEND 1613","EXTEND 1612"), ("VERIFIED 1 3196","VERIFIED 0 3196"),
                     ("LIVE+COLD","LIVE"), ("SENSOR 19 1","SENSOR 19 0"),
                     (Trial.success, "PASS JOINT PARITY")):
        assert old in log
        bad.append(dict(trial=log.replace(old, new, 1)))
    with redirect_stdout(None):
        valid = joint.assess(484, read(sample))
        assert valid[0] and joint.decide([valid,valid])
        cold = log.replace("SENSOR 0 0 630 77", "SENSOR 0 0 630 73", 1)
        assert cold!=log and not joint.assess(484, read(dict(sample, trial=cold)))[0]
        for change in bad:
            try:
                read(dict(sample, **change))
            except ValueError:
                continue
            raise AssertionError("accepted invalid "+str(list(change)))
    print("Warm and cold score controls passed, damaged reports rejected", len(bad))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable controls")
    self_test()
