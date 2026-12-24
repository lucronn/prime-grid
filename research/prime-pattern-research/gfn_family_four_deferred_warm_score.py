"""Verify all repeated screens and compare the prespecified final four sweeps."""

from contextlib import redirect_stdout
from decimal import Decimal as D
from itertools import islice

import gfn_family_four_deferred_warm_check as independent
from gfn_family_four_deferred_warm import BURN, SWEEPS, previous
from gfn_family_four_trio_score import verify, wave


def split(report):
    lines = iter(report["trial"].splitlines())
    prefix = list(islice(lines, 52))
    elapsed = wave.timing(iter(prefix[6:]), "SETUP")
    elapsed += sum(wave.duration(line.split()[-1]) for line in prefix[7:])
    initial = elapsed
    sweeps = []
    for number in range(SWEEPS):
        if next(lines, "") != f"SWEEP {number}":
            raise ValueError(f"Missing sweep {number}")
        block = list(islice(lines, 128))
        elapsed += sum(wave.duration(line.split()[-1]) for line in block if line.startswith("TRIAL "))
        if number+1 == BURN:
            preparation = elapsed
        sweeps.append(block)
    trailer = list(lines)
    wall = wave.timing(iter(trailer), "WALL")
    outer = D(str(report["trial_seconds"]))
    if not outer.is_finite() or not elapsed <= wall <= outer or trailer[1:] != ["PASS FOUR TRIO"]:
        raise ValueError("Inconsistent overall timing or terminator")
    print("Setup with controls, preheat only, scored, wall", initial, preparation-initial,
          elapsed-preparation, wall)
    return ["\n".join(prefix+block+trailer) for block in sweeps], elapsed


def assess(report, index):
    if not __debug__:
        raise RuntimeError("Enable all receipt checks")
    panels, elapsed = split(report)
    audit = independent.check(report["trial"], index)
    assert audit["elapsed_ns"] == elapsed*10**9
    reference = previous.archived(index)
    accepted = []
    sensors = []
    totals = [D(0)]*3
    wins = 0
    for number, panel in enumerate(panels):
        if previous.prior.outcomes(panel) != reference:
            raise ValueError(f"Changed archive outcome in sweep {number}")
        sample = dict(report, trial=panel)
        with redirect_stdout(None):
            stats = verify(sample, index)
            if number >= BURN:
                accepted.append(previous.prior.evaluate(sample, index))
        mhz, temperatures = zip(*stats["sensors"], strict=True)
        if number in (0, 4, 9, 14, 19) or number >= BURN:
            print("Sweep, MHz, C, three totals, wins, gain", number, min(mhz), max(mhz),
                  min(temperatures), max(temperatures), *stats["totals"], stats["wins"][1],
                  round(stats["gain"], 8))
        if number >= BURN:
            sensors.extend(temperatures)
            wins += stats["wins"][1]
            totals = [a+b for a, b in zip(totals, stats["totals"], strict=True)]
            other = audit["per_sweep"][number-BURN]
            assert tuple(t*10**9 for t in stats["totals"]) == other["totals_ns"]
            assert other["wins"] == stats["wins"][1]
            assert other["min_c"] == min(temperatures) and other["max_c"] == max(temperatures)
            for name, values in [*other["by_order_ns"].items(),
                                 *zip(("half0", "half1"), other["by_half_ns"], strict=True)]:
                key = {"immediate-first": "159-first", "deferred-first": "grouped-first"}.get(name, name)
                assert D(values[1])/values[0] == stats["ratios"][key]
    scored = audit["scored"]
    assert scored["totals_ns"] == tuple(t*10**9 for t in totals)
    assert scored["wins"] == wins and scored["visits"] == 128
    assert scored["min_c"] == min(sensors) and scored["max_c"] == max(sensors)
    print("Panel, distinct windows, windows won, visits won", 8+index,
          scored["distinct_windows"], scored["windows_won"], wins)
    print("Scored seconds, gain, throughput", *totals, 1-totals[2]/totals[1], totals[1]/totals[2])
    print("Scored Celsius, first common overhead below 1% in ns", min(sensors), max(sensors),
          audit["first_below_one_percent_ns"])
    print("Meets timing and temperature criteria respectively", all(accepted), min(sensors) >= 74)
    return panels[BURN:], scored, all(accepted)


def self_test(index):
    independent.self_test()
    ref = independent.archive(index)
    lines = ref[:52]
    for number in range(SWEEPS):
        lines.extend([f"SWEEP {number}", *ref[52:-2]])
    lines.extend(["WALL 200.000000000", ref[-1]])
    report = dict(trial="\n".join(lines), trial_seconds=201)
    with redirect_stdout(None):
        _, cold, passed = assess(report, index)
        assert passed and cold["min_c"] < 74
        hot = [line.rsplit(" ", 1)[0]+" 74" if line.startswith("SENSOR ") else line for line in lines]
        _, warm, passed = assess(dict(report, trial="\n".join(hot)), index)
        assert passed and warm["min_c"] == 74
        # One losing sweep must veto success even when the pool passes.
        slower = hot.copy()
        for i in range(53+129*BURN, 53+129*(BURN+1)):
            if slower[i].startswith("TRIAL ") and slower[i].split()[4] == "2":
                slower[i] = slower[i].rsplit(" ", 1)[0]+" 0.075000000"
        _, pooled, passed = assess(dict(report, trial="\n".join(slower)), index)
        assert pooled["saving"] > .01 and not passed
        for damage in (dict(trial_seconds=199), dict(trial_seconds="NaN"), dict(trial_exit=1),
                       dict(trial_stderr="error"), dict(trial="\n".join(lines[1:]))):
            try:
                assess(report | damage, index)
            except ValueError:
                continue
            raise AssertionError("Accepted broken report")
    print("Checked thermal cutoff, losing sweep veto, outer clock, exit and record integrity")
