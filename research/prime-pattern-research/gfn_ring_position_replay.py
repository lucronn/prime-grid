"""Replay identical-input T4 slices, including order and thermal drift checks."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import Decimal as D
import json

from gfn_ring_position_t4 import ROUNDS, WARMUP, Trial, gfn_t4, split
from gfn_ring_split_replay import chain, resources, rows
from gfn_warp_replay import source_manifest


PIN = "aa1d5470da4e6de5c7f0f60a03d26b52b21ce72d5f86d52d7884ed4ae1b8a867"
PILOT = "58f8f2e3d6130e12cef7b664d728fedc690ff4537606ad8019dea3129c2dbbb5"
MIDPOINT = (ROUNDS+WARMUP)//2


def measurements(report):
    control, prior = source_manifest(split.Trial)
    actual = report["source"]
    assert prior == PILOT and {k for k in control if control[k] != actual[k]} == {
        "gfn_ring_chain.cuh", "gfn_ring_probe.cu"}
    bits = rows.schedule(actual, Trial, PIN)
    assert bits[792:1056].count("1") == 143 and bits[824:1056:33].count("1") == 4
    assert not report["trial_stderr"]
    lines = iter(report["trial"].splitlines())
    resources(lines, report["build_stderr"])
    assert next(lines) == "CHAIN START 1384FA3E 28 23068672 4"
    data, sensors = [], []
    for cycle in range(ROUNDS):
        for phase in ("PM" if cycle%2 else "MP"):
            sensor = next(lines).split()
            assert sensor[:3] == ["SENSOR", str(cycle), str("MP".index(phase))]
            clock, temperature = map(int, sensor[3:])
            assert 0 < clock <= 3000 and 0 <= temperature <= 120
            sensors.append((clock, temperature))
            steps = 33 if phase == "M" else 32
            offset = cycle*steps
            triples = bits[offset:offset+steps].count("1") if phase == "M" else 0
            orders = chain.ORDERS[::-1] if cycle%2 else chain.ORDERS
            for index, order in enumerate(orders):
                row = next(lines).split()
                assert row[:8] == f"CHAIN {cycle} {phase} {index} {order} {offset} {steps} {triples}".split()
                times = dict(zip(chain.ARMS, map(chain.positive, row[8:]), strict=True))
                times["F"] = min(times["C"], times["D"])
                data.append(chain.Slice(cycle, phase, order, steps, times))
    assert list(lines) == ["REPEATS 320", "CHAIN END 384 1056 1024 768", Trial.success]
    assert sum(chain.total(data, arm) for arm in chain.ARMS) <= 1000*D(str(report["trial_seconds"]))
    for start, stop in ((0, WARMUP), (WARMUP, MIDPOINT), (MIDPOINT, ROUNDS)):
        clocks, temps = zip(*sensors[2*start:2*stop], strict=True)
        print("Rounds", start, stop-1, "MHz", min(clocks), max(clocks), "°C", min(temps), max(temps))
    return [row for row in data if row.cycle>=WARMUP]


def fixed_positions(group):
    """Sum the two repetitions at each position before selecting the faster control."""
    matched = []
    for cycle in range(WARMUP, ROUNDS):
        six = [row for row in group if row.cycle==cycle]
        assert sorted(r.order for r in six) == sorted(chain.ORDERS)
        for position in range(3):
            times = {}
            for arm in chain.ARMS:
                pair = [row for row in six if row.order[position]==arm]
                assert len(pair)==2
                times[arm] = chain.total(pair, arm)
            times["F"] = min(times["C"], times["D"])
            matched.append(chain.Slice(cycle, six[0].phase, str(position), 2*six[0].steps, times))
    for arm in chain.ARMS:
        assert chain.total(matched, arm) == chain.total(group, arm)
    return matched


def gap(a, b):
    return 100*abs(a-b)/min(a,b)


def evaluate(data):
    steps = sum(row.steps for row in data)
    assert len(data)==96 and steps==3120
    print("Scored totals CRDF ms", *(chain.total(data, arm) for arm in "CRDF"))
    wins = sum(row.times["R"] < row.times["F"] for row in data)
    pooled = [chain.saving(data, "R", arm) for arm in "CDF"]
    chain.show(f"R wins {wins}/96 vs F, pooled savings vs C D F %", pooled)
    passed = min(pooled)>=1 and gap(chain.total(data,"C"),chain.total(data,"D"))<1
    all_slots = []
    hot_first = True
    for phase in "MP":
        group = [row for row in data if row.phase==phase]
        halves = [group[:24], group[24:]]
        assert len(group)==48 and halves[0][-1].cycle < MIDPOINT <= halves[1][0].cycle
        gains = [chain.saving(part, "R", "F") for part in (group,*halves)]
        drift = [gap(*(chain.total(part, arm) for part in halves)) for arm in chain.ARMS]
        duplicates = [gap(chain.total(part,"C"),chain.total(part,"D")) for part in halves]
        relative = []
        for arm in "CD":
            for earlier in (True, False):
                part = [r for r in group if (r.order.index("R")<r.order.index(arm))==earlier]
                assert len(part)==24
                relative.append(chain.saving(part,"R",arm))
        passed &= gains[0]>=D(".5") and min(gains+relative)>0 and max(drift+duplicates)<=2
        chain.show(phase+" ms/step CRDF", [chain.total(group,a)/sum(r.steps for r in group) for a in "CRDF"])
        chain.show(phase+" gain vs F overall and halves, before/after C and D %", gains+relative)
        chain.show(phase+" absolute half drifts CRD and duplicate gaps %", drift+duplicates)
        matched = fixed_positions(group)
        all_slots.extend(matched)
        for label, part in (("pooled", matched), ("first half", matched[:12]), ("last half", matched[12:])):
            savings = [chain.saving(part[i::3], "R", "F") for i in range(3)]
            chain.show(phase+" position gains % "+label, savings)
            if label=="pooled":
                passed &= min(savings)>0
            if label=="last half":
                hot_first &= savings[0]>0
    matched_gain = chain.saving(all_slots,"R","F")
    passed &= matched_gain>=1
    print("Pooled position gain %", round(matched_gain, 6),
          "hot first wins", hot_first, "thermal and position checks", passed)
    return passed, hot_first


def replay(attempt):
    runner = gfn_t4.supervisor(Trial)
    folder = runner.latest(chain.RACE/("cuda-"+Trial.name), attempt)
    with redirect_stdout(None):
        report = gfn_t4.inspect_run(folder, runner)
    ledger = json.loads((folder/"budget.json").read_bytes())
    entry, = ledger["history"]
    assert entry["zero_balance"] and ledger["metered"] == 0
    print(folder.name, "report", entry["report_sha256"])
    print("Build, trial, received, released s", report["build_seconds"], report["trial_seconds"],
          entry["received"]-entry["started"], entry["released"]-entry["started"])
    print("Checks, peak rate, elapsed equivalent, metered CU", len(entry["meter_checks"]),
          entry["peak_rate"], ledger["elapsed_estimate"], ledger["metered"])
    return evaluate(measurements(report))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable verification assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("attempt")
    replay(parser.parse_args().attempt)
