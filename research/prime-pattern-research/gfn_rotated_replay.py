"""Validate a supervised rotation receipt and compare matched transition costs."""

from argparse import ArgumentParser
from contextlib import redirect_stderr, redirect_stdout
from decimal import Decimal, localcontext
from hashlib import sha256
import json
from math import prod

import gfn_dither_columns_receipt as pilot
import gfn_dither_columns_replay as budget
import gfn_rotated_t4 as gpu
import gfn_scalar_transition_replay as matched


MANIFESTS = {
    "high": "7216dc95eaa7b13d18383e30a2da004d8325544c50388b1848dfee2335267326",
    "low": "ef69bb745fe7989b589b1d4fe6fadc5f42f426305953d47c9ab4b332375f46f6",
}


def order_sensitivity(rows):
    """Range of constant rotated/original ratios if only the second arm slows."""
    first = [times[1]/times[0] for times, _, order, _ in rows if order]
    second = [times[1]/times[0] for times, _, order, _ in rows if not order]
    low, high = max(first), min(second)
    if low > high:
        print("No constant ratio fits nonnegative second-arm penalties.")
        return
    print("Possible savings %, slow second",
          round(100*(1-high), 6), round(100*(1-low), 6))
    for ratio in (Decimal(1), Decimal(".99")):
        if low <= ratio <= high:
            penalties = [ratio/r for r in first] + [r/ratio for r in second]
            assert min(penalties) >= 1
            print("Assumed ratio, max required slowdown %", ratio,
                  round(100*(max(penalties)-1), 6))
    assert len(first) == len(second)
    equal = prod(first+second)**(Decimal(1)/len(rows))
    print("Saving % with equal geometric mean order effects", round(100*(1-equal), 6))


def measurements(point, report):
    d, reverse = pilot.POINTS[point], int(point == "low")
    assert report["odd"] == d and report["reverse"] == reverse and report["witness"] == 3
    assert report["calibration"] == "gfn-rotated-"+point and not report["trial_stderr"]
    lines = report["trial"].splitlines()
    assert len(lines) == 25 and lines[0] == f"DEVICE Tesla T4 7.5 D {d} W 3"
    assert lines[-1] == "PASS TRANSITION"
    no_spills = True
    for i, line in enumerate(lines[1:5]):
        tag, idx, regs, local, shared, blocks = line.split()
        assert (tag, idx) == ("KERNEL", str(i))
        pilot.check_kernel(f"KERNEL {i+13} {regs} {local} {shared} {blocks}", i+13)
        if i >= 2:
            no_spills &= int(local) == 0
    costs = {1: [], 3: []}
    for i, line in enumerate(lines[16:-1]):
        block = i//2
        phase = (i%2) ^ (block%2) ^ reverse
        order = int(block in (1, 2)) ^ phase ^ reverse
        multiplier = 1 if phase else 3
        times = pilot.times(line, f"CARRY {block} {multiplier} {order}", 2)
        costs[multiplier].append(times)
    diagnostic = sum(8*sum(t) for batch in costs.values() for t in batch)
    remaining = Decimal(str(report["trial_seconds"])) - diagnostic/1000
    result = matched.transition_blocks(d, reverse, lines[5:16], remaining)
    return result, costs, no_spills


def replay(point, attempt):
    trial = gpu.configuration(point)
    runner = gpu.gfn_t4.supervisor(trial)
    base = runner.latest(pilot.RACE/("cuda-"+trial.name), attempt)
    with redirect_stdout(None), redirect_stderr(None):
        report = gpu.gfn_t4.inspect_run(base, runner)
    manifest = sha256(json.dumps(report["source"], sort_keys=True).encode()).hexdigest()
    assert manifest == MANIFESTS[point]
    result, costs, no_spills = measurements(point, report)
    ledger = json.loads((base/"budget.json").read_bytes())
    receipt, = ledger["history"]
    assert ledger["metered"] == max(0, ledger["initial_balance"]-receipt["release_meter"]["balance"])
    print(point, base.name, "report", receipt["report_sha256"])
    print("Build/trial/received/idle seconds", *(round(t, 3) for t in
          (report["build_seconds"], report["trial_seconds"], receipt["received"]-receipt["started"],
           receipt["released"]-receipt["started"])))
    print("Live checks, peak, elapsed and metered CU", len(receipt.get("meter_checks", [])),
          receipt["peak_rate"], round(ledger["elapsed_estimate"], 6), ledger["metered"])
    print(report["trial"].strip())
    for multiplier, rows in costs.items():
        old, new = (sum(values)/4 for values in zip(*rows, strict=True))
        print("Isolated", multiplier, old, new, "savings %", round(budget.savings(old, new), 6))
    _, original, _, _ = budget.prior()
    passed, _, _, _ = matched.compare(result, original, "rotated")
    print("Transition and resource gates", passed, no_spills)
    rows = result[0][0] + result[0][1]
    for name, group in zip(("mixed", "plain", "combined"), (*result[0], rows), strict=True):
        print("Sensitivity", name)
        order_sensitivity(group)
    samples = []
    for i in range(len(rows)):
        rest = rows[:i] + rows[i+1:]
        samples.append(budget.savings(budget.raw(rest, 0), budget.raw(rest, 1)))
    print("Raw savings % omitting one block", round(min(samples), 6), round(max(samples), 6))
    return result, passed and no_spills


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all replay checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("attempt")
    parser.add_argument("--point", choices=pilot.POINTS, default="high")
    args = parser.parse_args()
    with localcontext() as context:
        context.prec = 60
        replay(args.point, args.attempt)
