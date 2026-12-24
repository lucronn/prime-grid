"""Independently score the B/P timing contrast and check the public composite."""

from contextlib import redirect_stdout
from decimal import Decimal, localcontext
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import re
from subprocess import run
import sys
from tempfile import TemporaryDirectory

from gfn_discovery_match_t4 import manifest
from gfn_discovery_middle_reuse_receipt import fixture, pooled
from gfn_discovery_signed_middle_receipt import assess_rows, read
from gfn_family_column_middle_recount import ORDERS, REVERSED, recount, self_test
from gfn_family_column_middle_t4 import canonical
from gfn_family_ordinal_score import translate
import gfn_family_peer_t4 as worker
import gfn_t4


TO_READER = {"B": "K", "P": "N", "K": "B"}
FROM_READER = {v: k for k, v in TO_READER.items()}


def assess(trial, report, original):
    trial.from_record(report)
    assert report["attempt"] != original["attempt"]
    assert report["elf_exit"] == 0 and "V13.0.88" in report["version"]
    assert report["dispatch"] == worker.PACKED and report["kernels"] == worker.EXPECTED
    assert report["trial"].splitlines()[-19:] == [*canonical(original), trial.success]
    orders = tuple("".join(TO_READER[x] for x in row) for row in report["order"])
    assert orders in (ORDERS, REVERSED)
    log = translate(report["trial"], TO_READER)
    assert translate(log, FROM_READER) == report["trial"]
    short = "\n".join(log.splitlines()[:-19]+[trial.success])
    with localcontext(prec=60):
        rows = read(dict(report, trial=short), orders=orders, success=trial.success,
                    reference_end=3196, registers=worker.registers)
        totals = pooled(*rows[:2])
        with redirect_stdout(None):
            exact = recount(log.replace(trial.success, "PASS STAGED MIDDLE"), orders,
                            trial_seconds=report["trial_seconds"])
            decimal = assess_rows(*rows, orders=orders)

        def dec(x):
            return Decimal(x.numerator)/x.denominator

        for arm in "NB":
            passed, ratio, peak, setup, fees = exact[arm]
            eligible, *charges = decimal[arm]
            assert passed == (eligible and totals[arm][2] < totals["K"][2])
            assert charges == [dec(ratio), dec(peak), dec(setup), tuple(map(dec, fees))]
        print("All 18 image and parity pairs and both clock recounts agree")
        clocks, temps = zip(*rows[2], strict=True)
        print("MHz, temperatures", min(clocks), max(clocks), min(temps), max(temps))
        for label, arm in TO_READER.items():
            print(label, "GPU, host, inclusive ms", *totals[arm])
        gains = [100*(1-b/a) for a, b in zip(totals["K"], totals["N"], strict=True)]
        print("P versus B, GPU, host and inclusive savings %", *(round(g, 8) for g in gains))
        for clock in (0, 1):
            changes = [100*(1-rows[0][i, "N"][clock]/rows[0][i, "K"][clock]) for i in range(2, 8)]
            print(("GPU", "host")[clock], "pair gains %", *(round(x, 6) for x in changes))
    print("P gate, worst ratio, peak, setup, fees", exact["N"])
    return exact["N"]


def synthetic(trial, original, build):
    sample = fixture()
    lines = []
    for raw in sample["trial"].splitlines():
        if raw.startswith(("REFERENCE 3197 ", "REFERENCE 4781 ")):
            continue
        raw = re.sub(r"^(KERNEL [KNB] [13]) 64 ", r"\1 60 ", raw)
        raw = re.sub(r"^VERIFIED ([4-7]) ", r"PAIRED \1 ", raw)
        if raw.startswith("PASS "):
            lines.extend(canonical(original))
            raw = trial.success
        lines.append(raw)
    for r, order in enumerate(trial.identity["order"]):
        start = next(i for i, line in enumerate(lines) if line.startswith(f"BEGIN {r} "))
        for slot, arm in enumerate(order):
            i = start+2+3*slot
            middle = lines[i].split()[-1]
            # The older K beats P in this control. Only comparison to B can pass.
            ms = {"B": 5900, "P": 5841, "K": 5800}[arm]
            lines[i] = f"TIMED {r} {TO_READER[arm]} {ms:.6f} {ms:.6f} {middle}"
            lines[i+1] = f"BOUNDARY {r} {TO_READER[arm]} 7.000000 9.000000"
    log = translate("\n".join(lines), FROM_READER)
    sample.update(trial=log, build_stderr=build, attempt="synthetic", version="V13.0.88",
                  elf_exit=0, kernels=worker.EXPECTED, dispatch=worker.PACKED, **trial.identity)
    with redirect_stdout(None):
        assert assess(trial, sample, original) == (True, Fraction(99, 100), Fraction(5841, 1584),
                                                 30, (7, 9, 12))
        bad = [dict(sample, kernels={}), dict(sample, dispatch="wrong")]
        for before, after in (("RESTART 3", "RESTART 4"), ("KERNEL P 3 60", "KERNEL P 3 61"),
                              ("TIMED 4 P", "TIMED 4 B"), (canonical(original)[-1], "bad")):
            assert before in log
            bad.append(dict(sample, trial=log.replace(before, after, 1)))
        for altered in bad:
            try:
                assess(trial, altered, original)
            except (ValueError, RuntimeError, AssertionError):
                continue
            raise AssertionError("accepted a damaged peer report")
        for modified in (log.replace("SENSOR 7 3 855 75", "SENSOR 7 3 855 73"),
                         re.sub(r"BOUNDARY ([2-7]) P 7\.", r"BOUNDARY \1 P 87.", log)):
            assert not assess(trial, dict(sample, trial=modified), original)[0]
    print("B denominator, chronology, six damaged reports, temperature and inclusive fees checked")


def preflight(trial, data, original, folder):
    from gfn_discovery_match_t4 import PREPARE
    from gfn_family_column_connected import Trial as control
    from gfn_family_peer_link import check_host

    assert "{" + ",".join(map(json.dumps, trial.identity["order"])) + "}" in data[worker.UNIT]
    assert f"uint32_t({trial.identity['seed']}ULL)" in data[PREPARE]
    for local in (True, False):
        assert trial.build("g++-13", local) == control.build("g++-13", local)
    with TemporaryDirectory() as tmp:
        for name, code in data.items():
            if name.endswith(".py"):
                (Path(tmp)/name).write_text(code)
        test = f"""import sys
sys.argv.append("--remote")
from peer_case import REVERSE
from gfn_family_peer_t4 import configuration, inspect_device
trial = configuration(REVERSE)
assert trial.identity == {trial.identity!r} and trial.files == {trial.files!r}
assert trial.build('g++-13', True) == {trial.build('g++-13', True)!r}
"""
        run([sys.executable, "-B", "-S", "-E", "-c", test], cwd=tmp, check=True, timeout=15)
    self_test()
    if folder:
        assert worker.inspect_images(folder) == (worker.EXPECTED, worker.PACKED)
        build = (folder/"compiler.txt").read_text()
        synthetic(trial, original, build)
        print("Offline native pin and register checks passed")
    check_host({name: body for name, body in data.items() if not name.endswith(".py")})


def verify(trial, attempt, original):
    from mersenne_guarded_replay import RACE

    runner = gfn_t4.supervisor(trial)
    folder = runner.latest(RACE/("cuda-"+trial.name), attempt)
    budget = json.loads((folder/"budget.json").read_bytes())
    record, = budget["history"]
    assert record["zero_balance"] is True and budget["metered"] == 0 and not budget["active"]
    with redirect_stdout(None):
        report = gfn_t4.inspect_run(folder, runner)
    data = trial.payload()
    assert report["attempt"] == attempt
    assert report["source"] == {k: sha256(v.encode()).hexdigest() for k, v in data.items()}
    print("Attempt, receipt, manifest", attempt, record["report_sha256"], manifest(data))
    print("Build, trial, receipt and release seconds, checks, estimated and billed CU",
          report["build_seconds"], report["trial_seconds"], record["received"]-record["started"],
          record["released"]-record["started"], len(record["meter_checks"]),
          budget["elapsed_estimate"], budget["metered"])
    return assess(trial, report, original)
