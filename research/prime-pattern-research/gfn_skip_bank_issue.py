"""Stress the selected column schedule with the actual encoded Turing issue distances."""

from argparse import ArgumentParser
from collections import Counter
from pathlib import Path

from gfn_skip_counts import opcode, verified
from gfn_skip_direct_counts import Counts, mix
from gfn_skip_middle_scout_counts import analyze
from gfn_skip_root_stalls import LOAD_BYTES, controls
from gfn_skip_signal_counts import ACQUIRE, paths


METRICS = ("visits", "distances", "waits", "loads", "bytes")


def profile(folder):
    kernels = verified(folder)
    schedules = controls(folder, kernels)
    middle = analyze(folder, kernels)[-1]
    results = []
    for name, code in kernels.items():
        if "8pipeline" not in name:
            continue
        starts, _, _, _, _ = paths(code, False, ordering_check=lambda _, __, starts: starts)
        histograms = mix(code, starts, by_pc=True)
        roles = []
        for counts in histograms:
            stats = Counter(visits=counts.total())
            for pc, n in counts.items():
                distance, wait = schedules[name][pc]
                stats["distances"] += n*distance
                stats["waits"] += n*bool(wait)
                op = opcode(code[pc])
                if op.startswith("LDG."):
                    stats["loads"] += n
                    stats["bytes"] += n*(4 if op == ACQUIRE else LOAD_BYTES[op])
            roles.append(stats)
        roles.append(middle)
        results.append({key: tuple(row[key] for row in roles) for key in METRICS})
    assert len(results) == 2 and results[0] == results[1], folder
    return results


def paired(work):
    return Counts(work, (0, 0, 0, 0)).paired(1)


def compare(control, revised):
    for key in METRICS:
        old, new = control[key], revised[key]
        print(key, sum(old), sum(new), f"{100*(1-sum(new)/sum(old)):.6f}%")
    for cost in (0, 4, 16, 64):
        def prices(data):
            return tuple(d+cost*w for d, w in zip(data["distances"], data["waits"], strict=True))

        previous, proposal = prices(control), prices(revised)
        ratios = [100*(1-y/x) for x, y in zip(paired(previous), paired(proposal), strict=True)]
        print("Wait cost, distance saving %, min, max, losses", cost,
              round(100*(1-sum(proposal)/sum(previous)), 6), round(min(ratios), 6),
              round(max(ratios), 6), sum(r < 0 for r in ratios))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable issue checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("direct", type=Path)
    parser.add_argument("native", type=Path)
    args = parser.parse_args()
    for point in ("one", "four"):
        control = profile(args.direct/f"constant_{point}")[0]
        packed = profile(args.native/f"packed_{point}")[0]
        assert sum(control["visits"]) == 143_396_040 and sum(packed["visits"]) == 135_885_544
        print("Packed", point, "both multipliers")
        compare(control, packed)
        if point == "one":
            joined = profile(args.native/"joined_one")[0]
            print("Unpacked", point, "both multipliers")
            compare(control, joined)
