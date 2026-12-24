"""Compare immediate and one-slot three-bit lookups on the two archived T4 panels."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from hashlib import sha256
import json
from pathlib import Path
from subprocess import run
import sys
from tempfile import TemporaryDirectory

import gfn_family_four_filter as prior
import gfn_t4


DRIVER = Path(__file__).name
ORIGINAL = (
    "115c7ef7d0e5da5b3dcb60c97cf27f978596f0839dd38d4c17c4df929678bf8c",
    "4bab86c3af37a1480014eac5bd7025712d0e6114463cc1bfb7c7129ba304c8fd",
)


def payload(index):
    from gfn_discovery_match_t4 import manifest
    from gfn_family_four_deferred import deferred, model, wave
    from gfn_five_sources import _replace

    data = prior.payload(index)
    assert manifest(data) == ORIGINAL[index]
    # Move the published three-bit join from arm 2 to arm 1. The extra
    # namespace imports let arm 2 use the same arithmetic as before.
    plain = "namespace four_wave {"
    grouped = """namespace grouped_wave {
using four_wave::inverse128;
using four_wave::tag;
using four_wave::confirm;"""
    name = wave.HEADER_WAVE.name
    source = data[name]
    data[name] = _replace(data[prior.trio.GROUPED], grouped, plain)
    assert data[name] == model.filtered(source)
    data[prior.trio.GROUPED] = _replace(deferred(source), plain, grouped)
    data[DRIVER] = (gfn_t4.DIR/DRIVER).read_text()
    return data


def configuration(index):
    original = prior.configuration(index)

    class Trial(original):
        name = f"gfn-family-four-deferred-{index}"
        driver = DRIVER
        files = (*original.files, DRIVER)
        identity = dict(original.identity, calibration=name, deferred_slots=[0, 1])

        @staticmethod
        def payload():
            return payload(index)

    return Trial


def archived(index):
    from gfn_family_four_filter_price import RECEIPTS

    name, _, digest = RECEIPTS[index]
    raw = (gfn_t4.DIR/name).read_bytes()
    assert sha256(raw).hexdigest() == digest
    rows = prior.outcomes(raw.decode("ascii"))
    assert len(rows) == 141
    return rows


def preflight(trial, data, index):
    import gfn_family_four_deferred as deferred

    archived(index)
    # The original preflight imports its own worker by name. Check the
    # derived worker separately in the same dependency-free environment.
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name, body in data.items():
            (folder/name).write_text(body)
        check = f"""
from gfn_discovery_grid_case import RUN
from gfn_family_four_deferred_t4 import configuration
trial = configuration(RUN)
assert RUN == {index} and trial.files == {trial.files!r}
assert trial.identity == {trial.identity!r} and trial.driver == {DRIVER!r}
assert trial.window == {trial.window} and trial.success == {trial.success!r}
assert trial.build("g++-13", False) == {trial.build("g++-13", False)!r}
"""
        run([sys.executable, "-B", "-E", "-S", "-c", check], cwd=folder, check=True, timeout=10)
    deferred.main()
    # Compile the actual paired unit and run all 42 control rows under UBSan.
    prior.preflight(prior.configuration(index), data)


def evaluate(report, index):
    from gfn_family_four_trio_score import verify as score

    assert prior.outcomes(report["trial"]) == archived(index)
    # Retain the published decision rule, including its primary archive
    # check. Read numerical fields separately to label the new arms.
    with redirect_stdout(None):
        passed = prior.evaluate(report, index)
        result = score(report, index)
    print("Panel, matching archived rows", 8+index, 141)
    mhz, temperatures = zip(*result["sensors"], strict=True)
    print("MHz, Celsius, any below 74 C", min(mhz), max(mhz), min(temperatures),
          max(temperatures), result["cold"])
    print("Arms incumbent, immediate, deferred. Scored seconds", *result["totals"])
    print("Setup seconds, warm-inclusive peaks", result["setup"], *result["inclusive"])
    print("Active blocks, local bytes", result["active"], result["local"])
    print("Checks per arm", *result["checks"])
    print("Deferred wins of 32 vs immediate", result["wins"][1])
    labels = {"159-first": "immediate-first", "grouped-first": "deferred-first"}
    for key, value in sorted(result["ratios"].items()):
        print(labels.get(key, key), "deferred / immediate", round(value, 9))
    print("Meets short comparison thresholds", passed)
    return passed


def verify(trial, attempt, index, data):
    from mersenne_guarded_replay import RACE

    runner = gfn_t4.supervisor(trial)
    folder = runner.latest(RACE/("cuda-"+trial.name), attempt)
    ledger = json.loads((folder/"budget.json").read_bytes())
    entry, = ledger["history"]
    assert entry["zero_balance"] is True and ledger["metered"] == 0
    with redirect_stdout(None):
        report = gfn_t4.inspect_run(folder, runner)
    assert report["source"] == {k: sha256(v.encode()).hexdigest() for k, v in data.items()}
    print("Attempt, report, billed CU", folder.name, entry["report_sha256"], ledger["metered"])
    print("Build, trial, receipt, release, checks", report["build_seconds"], report["trial_seconds"],
          entry["received"]-entry["started"], entry["released"]-entry["started"],
          len(entry["meter_checks"]))
    print("Raw trial SHA-256", sha256(report["trial"].encode()).hexdigest())
    return evaluate(report, index)


def main():
    if not __debug__:
        raise RuntimeError("Enable all verification checks")
    if "--remote" in sys.argv:
        from gfn_discovery_grid_case import RUN
        return gfn_t4.main(configuration(RUN), __doc__)
    cli = ArgumentParser(description=__doc__, allow_abbrev=False)
    cli.add_argument("--replication", action="store_true")
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument("--status", action="store_true")
    mode.add_argument("--run", metavar="MANIFEST")
    mode.add_argument("--verify", metavar="ATTEMPT")
    args = cli.parse_args()
    index = int(args.replication)
    trial = configuration(index)
    if args.status:
        sys.argv[1:] = ["--status"]
        return gfn_t4.main(trial, __doc__)

    from gfn_discovery_match_t4 import manifest

    data, _ = gfn_t4.package(gfn_t4.supervisor(trial))
    digest = manifest(data)
    print("Manifest", digest)
    if args.verify is not None:
        return verify(trial, args.verify, index, data)
    if args.run is not None:
        gfn_t4.require(args.run == digest, "source changed since preflight")
    preflight(trial, data, index)
    if args.run is not None:
        from gfn_inverse_t4 import run_free

        trial.payload = staticmethod(lambda: data)
        report = run_free(trial)
        return verify(trial, report["attempt"], index, data)


if __name__ == "__main__":
    main()
