"""Recount K/D/S timings from one or more T4 report.json files, offline.

This checks timing evidence only. Source, executable and lease checks live in
the trial verifiers. All inputs are the printed millisecond strings.
"""

import argparse
from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path
import re
from statistics import median


ARMS = "KDS"
ORDERS = {"".join(order) for order in permutations(ARMS)}
STEPS = {"M": 33, "P": 32}
# Populations of consecutive 33-bit slices after the leading bit and the
# indicated initialization, from parity_schedule.h (SHA-256 ac9fda17659a69a4…).
TRIPLES = {
    28: (13, 18, 16, 23, 17, 18, 18, 12, 15, 17, 20, 13, 15, 21, 15, 11, 18, 11),
    52: (18, 17, 20, 20, 17, 18, 12, 15, 18, 18, 14, 13, 22, 18, 12, 14, 12, 13),
}


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def picoseconds(value):
    require(re.fullmatch(r"[0-9]{1,4}\.[0-9]{9}", value), "invalid milliseconds")
    ticks = int(value.replace(".", ""))
    require(ticks > 0, "nonpositive time")
    return ticks


def measurements(report):
    require(report["trial_exit"] == 0 and not report["trial_stderr"] and "error" not in report,
            "failed trial")
    lines = report["trial"].splitlines()
    require(lines[-1].startswith("PASS ") and lines[-2] == "CHAIN END 36 594 576 72",
            "missing completion")
    chain = [line.split() for line in lines if line.startswith("CHAIN ")]
    require(len(chain) == 38, "incomplete or duplicate slices")
    init = int(chain[0][3])
    require(init in TRIPLES and chain[0] == f"CHAIN START 15E064A8 {init} 23068672 2097152 7".split(),
            "unexpected initialization")
    groups = {"M": [], "P": []}
    first = chain[1][2]
    require(first in STEPS, "unexpected phase")
    phases = "MP" if first == "M" else "PM"
    for block, phase in enumerate(phases + phases[::-1] + phases):
        cycle = block // 2
        by_order = {}
        count = STEPS[phase]
        for part in range(6):
            row = chain[1 + block*6 + part]
            require(len(row) == 14, "wrong number of times")
            order = row[4]
            index = cycle*6 + part
            triples = TRIPLES[init][index] if phase == "M" else 0
            expected = f"CHAIN {cycle} {phase} {part} {order} {index*count} {count} {triples}"
            require(row[:8] == expected.split(), f"slice {block}/{part} out of sequence")
            # Columns always use K,D,S order, regardless of execution order.
            by_order[order] = tuple(map(picoseconds, row[8:]))
        require(by_order.keys() == ORDERS, "unbalanced order panel")
        if cycle:  # Validate the warm cycle but never score it.
            groups[phase].append(by_order)
    return init, groups


def contrast(halves, base, test, steps, units_per_us):
    """Positive differences favor test. Thresholds use integer totals."""
    swapped = str.maketrans(base + test, test + base)
    third, = set(ARMS) - {base, test}
    positions = [[] for _ in range(3)]
    ahead, behind, cycle_totals = [], [], []
    for half in halves:
        cycle_total = 0
        # Swap base and test while keeping the third arm in its slot.
        # Averaging each reciprocal pair cancels an additive position effect.
        for order, times in half.items():
            if order.index(base) > order.index(test):
                continue
            reverse = half[order.translate(swapped)]
            a = times[base] - times[test]
            b = reverse[base] - reverse[test]
            ahead.append(a)
            behind.append(b)
            cycle_total += a + b
            positions[order.index(third)].append(a + b)
        cycle_totals.append(cycle_total)
    delta = ahead + behind
    total = sum(delta)
    controls = sum(row[base] for half in halves for row in half.values())
    wins = sum(d > 0 for d in delta)
    splits = cycle_totals + [sum(ahead), sum(behind)]
    scale = steps * units_per_us
    gate = wins >= 9 and min(splits) > 0 and (base != "K" or total >= 30 * 12 * scale)
    swaps = [v for group in positions for v in group]
    return dict(
        wins=wins, gate=gate, mean=total/(12*scale), median=median(delta)/scale,
        percent=100*total/controls, speedup=controls/(controls-total),
        halves=[v/(6*scale) for v in cycle_totals],
        order=[v/(6*scale) for v in splits[2:]],
        omit_one=[(total-d)/(11*scale) for d in (max(delta), min(delta))],
        slot=[sum(group)/(4*scale) for group in positions],
        swap_wins=sum(v > 0 for v in swaps), worst_swap=min(swaps)/(2*scale),
    )


def display(values):
    return "/".join(f"{v:.3f}" for v in values)


def recount(report):
    init, groups = measurements(report)
    print(report["attempt"], "initial steps", init, "12 scored slices per phase")
    print("µs/step. Order = control first / test first. Slot = third arm first / middle / last.")
    gates = {"D": True, "S": True}
    for phase, cycles in groups.items():
        steps = STEPS[phase]
        for clock, start in (("GPU", 0), ("host", 3)):
            ps = [{order: dict(zip(ARMS, t[start:start+3])) for order, t in cycle.items()}
                  for cycle in cycles]
            ns = [{order: {arm: (time+500)//1000 for arm, time in row.items()}
                   for order, row in cycle.items()} for cycle in ps]
            means = [sum(t[arm] for cycle in ns for t in cycle.values())/(12*steps*1000)
                     for arm in ARMS]
            print(phase, clock, "K/D/S", display(means))
            for base, test in ("KD", "KS", "DS"):
                result = contrast(ns, base, test, steps, 1000)
                exact = contrast(ps, base, test, steps, 1_000_000)
                for key in ("wins", "gate", "swap_wins"):
                    require(result[key] == exact[key], f"rounding changed {key}")
                gates[test] &= result["gate"]
                print(f"  {base}-{test} {result['mean']:.3f} median {result['median']:.3f}"
                      f" {exact['percent']:.6f}% {exact['speedup']:.6f}x"
                      f" wins {result['wins']}/12 halves {display(result['halves'])}"
                      f" order {display(result['order'])} omit-one {display(result['omit_one'])}"
                      f" slot {display(result['slot'])} swaps {result['swap_wins']}/6"
                      f" worst {result['worst_swap']:.3f}")
    print("Timing gates only", gates)
    return gates


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reports", type=Path, nargs="+")
    for path in parser.parse_args().reports:
        data = path.read_bytes()
        print(path, "SHA-256", sha256(data).hexdigest())
        recount(json.loads(data))
