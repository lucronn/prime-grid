"""Independently check balanced and pooled mixed middle measurements, entirely offline."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from fractions import Fraction as Q
import json

from gfn_discovery_float_front_floor import certificate, control
import gfn_discovery_float_middle_check as reader
from gfn_discovery_float_middle_check import require


BALANCE = reader.Layout(
    "gfn-discovery-float-balance",
    "0d8dfb0bf1bed438c7fac2f59589ac06e72d35c6185bbee453789e46a4c1ca16",
    reader.KERNELS[:4] + (
        ("BS", "8balancedILb1E", 768, 0, 51200),
        ("BL", "8balancedILb0E", 768, 0, 51200),
        ("TS", "6pooledILb1E", 256, 17408, 0),
        ("TL", "6pooledILb0E", 256, 17408, 0),
    ),
    "PASS FLOAT BALANCE",
)


def sensitivity(groups):
    """Hold the measured middle ratio fixed and grant the previous boundary floor."""
    # The packed floor and K middle are affine in wide/high product weight.
    # K's convex boundary lies below its chord. The resulting positive-denominator
    # fractional linear bound on total saving therefore peaks at an endpoint.
    endpoints = [(*control(t), certificate(t)) for t in (Q(0), Q(1))]
    for clock, name in enumerate(("event", "wall")):
        for arm in "BT":
            trial = sum(row[arm][clock] for row in groups)
            reference = sum(row["K"][clock] for row in groups)
            ratio = Q(trial, reference)
            omit = [Q(trial-row[arm][clock], reference-row["K"][clock]) for row in groups]
            print(name, arm, "leave-one-round-out time change vs K %",
                  *(round(float(100*(r-1)), 6) for r in (min(omit), max(omit))))
            required = [(ratio-1)*middle/front for front, middle, _ in endpoints]
            savings = [1-(floor+ratio*middle)/(front+middle) for front, middle, floor in endpoints]
            print(name, arm, "required K boundary saving %, weights 1 and 2",
                  *(round(float(100*s), 6) for s in required))
            print(name, arm, "conditional upper bound on step saving %",
                  round(float(100*max(savings)), 6))


def check(report):
    groups = reader.read(report, BALANCE)
    decisions = reader.screen(groups)
    sensitivity(groups)
    return decisions


def self_test():
    from gfn_discovery_float_balance_t4 import Trial

    sample = reader.self_test(BALANCE, Trial)
    faults = (
        ("trial", "TS 80 17408 0 3", "TS 80 17408 0 2"),
        ("trial", "BS 80 51200 0 1", "BS 80 50176 0 1"),
        ("trial", "PASS FLOAT BALANCE", "PASS FLOAT MIDDLE"),
        ("build_stderr", "6pooledILb1E", "6pooledILb0E"),
        ("build_stderr", "8balancedILb0E", "8togetherILb0E"),
    )
    with redirect_stdout(None):
        assert check(sample) == {"B": True, "T": False}
        for key, old, new in faults:
            assert sample[key].count(old) == 1
            changed = dict(sample, **{key: sample[key].replace(old, new)})
            try:
                check(changed)
            except ValueError:
                continue
            raise AssertionError("accepted damaged record "+new)
    print("Additional balance-specific faults rejected", len(faults))


def verify(attempt):
    import gfn_t4
    from gfn_discovery_float_balance_t4 import Trial
    from mersenne_guarded_replay import RACE

    runner = gfn_t4.supervisor(Trial)
    folder = runner.latest(RACE/("cuda-"+BALANCE.calibration), attempt)
    with redirect_stdout(None):
        report = gfn_t4.inspect_run(folder, runner)
    ledger = json.loads((folder/"budget.json").read_bytes())
    receipt, = ledger["history"]
    require(receipt["zero_balance"] is True and ledger["metered"] == 0, "unexpected charge")
    print("Attempt, report SHA256, billed CU", attempt, receipt["report_sha256"], ledger["metered"])
    return check(report)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable synthetic checks")
    parser = ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--verify", metavar="ATTEMPT")
    args = parser.parse_args()
    self_test()
    if args.verify is not None:
        verify(args.verify)
