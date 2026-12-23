"""Replay the 130-epoch T4 receipt offline and recompute paired clock totals."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import Decimal
from hashlib import sha256
import json

from gfn_discovery_match_t4 import manifest
from gfn_discovery_split_t4 import Trial, assess
import gfn_t4
from mersenne_guarded_replay import RACE


SOURCE = "2bbfc8f759111e8106ada4fc29317813012db35dff93eaa8d8b7573c6faf8afc"
REPORT = "a7cca5771f6e41188a8d5632576ec132ddcc203a63d9d7c1d4305614ed67b950"


def totals(text):
    # Accumulate integer nanoseconds from the records,
    # independently of the paired reader and its Decimal ratios.
    rows, extra, draw = {}, {}, {}

    def ticks(field):
        return int(field.replace(".", ""))

    for line in text.splitlines():
        fields = line.split()
        if fields[0] == "TIMED":
            rows[int(fields[1]), fields[2]] = tuple(map(ticks, fields[3:5]))
        elif fields[0] == "BOUNDARY":
            extra[int(fields[1]), fields[2]] = sum(map(ticks, fields[-2:]))
        elif fields[0] == "BEGIN":
            draw[int(fields[1])] = sum(map(ticks, fields[-2:]))
    assert len(rows) == len(extra) == 16 and len(draw) == 8
    scored = range(2, 8)
    for key, (gpu, host) in rows.items():
        rows[key] = gpu, host, host+extra[key]+draw[key[0]]
    for clock, label in enumerate(("GPU", "host", "host incl. checkpoints and draws")):
        def cost(arm, indices):
            return sum(rows[i, arm][clock] for i in indices)

        control, trial = (cost(arm, scored) for arm in "KR")
        wins = sum(rows[i, "R"][clock] < rows[i, "K"][clock] for i in scored)
        print(label, "K/R ms", control/1e6, trial/1e6, "R wins", wins,
              "R time change %", 100*(trial/control-1))
        assert trial > control
        if clock < 2:
            assert wins == 2
        changes = []
        for omit in (1, 2, 3):
            keep = [i for i in scored if i//2 != omit]
            changes.append(100*(cost("R", keep)/cost("K", keep)-1))
        print("Omit each whole block, R time change %", *changes)


def verify(attempt):
    runner = gfn_t4.supervisor(Trial)
    folder = runner.latest(RACE/("cuda-"+Trial.name), attempt)
    with redirect_stdout(None):
        report = gfn_t4.inspect_run(folder, runner)
        data = Trial.payload()
    ledger = json.loads((folder/"budget.json").read_bytes())
    receipt, = ledger["history"]
    assert receipt["zero_balance"] and ledger["metered"] == 0
    assert receipt["report_sha256"] == REPORT
    assert len(data) == 39 and manifest(data) == SOURCE
    assert report["source"] == {name: sha256(body.encode()).hexdigest() for name, body in data.items()}
    print("Build, work, elapsed, release lag seconds", report["build_seconds"], report["trial_seconds"],
          receipt["released"]-receipt["started"], receipt["released"]-receipt["received"])
    print("Checks, estimated CU ceiling, debited CU", len(receipt["meter_checks"]),
          ledger["elapsed_estimate"], ledger["metered"])
    eligible, worst, *_ = assess(report)
    assert not eligible and worst > Decimal("1.003")
    totals(report["trial"])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the archived trial checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--attempt", default="")
    verify(parser.parse_args().attempt)
