"""Audit the interleaved signed GFN benchmark and its T4 receipt offline."""

from argparse import ArgumentParser
from collections import defaultdict
from contextlib import redirect_stderr, redirect_stdout
from dataclasses import dataclass
from decimal import Decimal as D, localcontext
from hashlib import sha256
import json

import gfn_pair_replay as pair
import gfn_t4


MANIFESTS = {
    "high": "b39f39e76dd54f58bc01146fc741613e10fa41fe0fc2dba421da494b8971133d",
    "low": "af2b250cce01a56982c5bd3049e8fe8b255c1477f7e6718e80206caf39245123",
}


@dataclass
class Timing(pair.Result):
    # Store every ratio for a worst-slice sensitivity outside the decision rule.
    ratios: tuple[list[D], list[D]]


def check_slices(lines):
    """Check printed means and retain arithmetic totals by actual first engine."""
    totals = defaultdict(lambda: (D(0), D(0)))
    blocks = []
    ratios = ([], [])
    for line in lines:
        fields = line.split()
        if len(fields) != 19 or fields[0] != "MATCH":
            raise ValueError("expected a block and four pairs of slice timings")
        block, phase, order, length = map(int, fields[1:5])
        if phase not in (0, 1):
            raise ValueError("invalid timing phase")
        means = tuple(map(pair.pilot.positive, fields[7:9]))
        samples = tuple(map(pair.pilot.positive, fields[11:]))
        counts = (96, 96, 96, 96+int(block == 3)) if phase else (99,)*4
        if sum(counts) != length:
            raise ValueError("inconsistent slice lengths")
        before = after = D(0)
        for i, count in enumerate(counts):
            # ABBA if the original engine starts the block, BAAB otherwise.
            # The printed pair is always original, signed.
            first = order ^ int(i in (1, 2))
            old = count*samples[2*i]
            new = count*samples[2*i+1]
            ratios[phase].append(new/old)
            before += old
            after += new
            for group in (("phase", phase), ("half", block//2), ("first", first)):
                left, right = totals[group]
                totals[group] = left+old, right+new
        # The mean and its components are independently rounded to seven places.
        for amount, mean in zip((before, after), means, strict=True):
            if abs(amount-length*mean) > length*D("1e-7"):
                raise ValueError(f"inconsistent weighted mean at block {block}, phase {phase}")
        blocks.append(" ".join(fields[:11]))
    return blocks, totals, ratios


def measurements(point, report):
    """Use the paired block and publication gates, then check actual slice orders."""
    if report["calibration"] != "gfn-rounded-"+point:
        raise ValueError("wrong rounded trial identity")
    lines = report["trial"].splitlines()
    if len(lines) != 18:
        raise ValueError("incomplete rounded trial or extra output")
    blocks, totals, ratios = check_slices(lines[9:-1])
    # Only adapt the validated identity and extended MATCH layout in a copy.
    # The original receipt, hashes and driver identity are checked by inspect_run.
    lines[9:-1] = blocks
    compact = dict(report, calibration="gfn-pair-"+point, trial="\n".join(lines))
    print("Block-level timing and resource checks")
    result = pair.measurements(point, compact)
    for group in ("phase", "half", "first"):
        for index in (0, 1):
            old, new = totals[group, index]
            gain = pair.savings(old, new)
            print("Slice totals", group, index, "original and signed ms", old, new,
                  "savings %", round(gain, 7))
            result.passed &= new < old
    print("All timing and resource gates passed", result.passed)
    print("Wins by block and slice", sum(new < old for rows in result.rows
          for (old, new), *_ in rows), sum(r < 1 for values in ratios for r in values))
    return Timing(**vars(result), ratios=ratios)


def replay(point, attempt):
    """Check the supervisor's report, pinned source list and meter before pricing."""
    from gfn_rounded_t4 import configuration

    trial = configuration(point)
    runner = gfn_t4.supervisor(trial)
    base = runner.latest(pair.pilot.RACE/("cuda-"+trial.name), attempt)
    with redirect_stdout(None), redirect_stderr(None):
        report = gfn_t4.inspect_run(base, runner)
    digest = sha256(json.dumps(report["source"], sort_keys=True).encode()).hexdigest()
    if digest != MANIFESTS.get(point):
        raise ValueError("rounded trial source manifest mismatch")
    ledger = json.loads((base/"budget.json").read_bytes())
    receipt, = ledger["history"]
    if receipt["zero_balance"] is not True:
        raise ValueError("rounded comparison requires a zero-balance assignment")
    initial = receipt["initial_meter"]["balance"]
    final = receipt["release_meter"]["balance"]
    if ledger["initial_balance"] != initial or ledger["metered"] != max(0, initial-final):
        raise ValueError("inconsistent metered usage")
    print(point, base.name, "report SHA256", receipt["report_sha256"])
    print("Build, trial, received and idle seconds", round(report["build_seconds"], 3),
          round(report["trial_seconds"], 3), round(receipt["received"]-receipt["started"], 3),
          round(receipt["released"]-receipt["started"], 3))
    print("Meter checks", len(receipt.get("meter_checks", [])), "peak CU/hour", receipt["peak_rate"],
          "estimated and metered CU", round(ledger["elapsed_estimate"], 6), ledger["metered"])
    print(report["trial"].strip())
    with localcontext() as context:
        context.prec = 60
        return measurements(point, report)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("high")
    parser.add_argument("--low")
    args = parser.parse_args()
    results = [replay(point, key) for point, key in vars(args).items() if key]
    print("Accepted inputs", len(results) if all(result.passed for result in results) else 0)
