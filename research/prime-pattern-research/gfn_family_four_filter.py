"""Paired T4 replay of one-bit and three-bit lookup with identical 159-start plans."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import Decimal
from hashlib import sha256
import json
from pathlib import Path
from subprocess import run
import sys
from tempfile import TemporaryDirectory

import gfn_family_four_trio as trio
import gfn_t4


DRIVER = Path(__file__).name
ORIGINAL = (
    "2a41dd197458108d1ee40c0318d256bacd6233a45f1789233594bd16552a4a32",
    "fe6e64aea4ee522334bef5839bc6cae4f2cba5ac464bf207b686895df9612c7b",
)
ARCHIVED = "1fd9d5d92bb599b1084ff29529f7db0d509229c28d4c42bc20f11810fb90a593"


def payload(index):
    from gfn_discovery_match_t4 import manifest
    from gfn_family_four_filter_model import filtered
    from gfn_five_sources import _replace

    data = trio.payload(index)
    assert manifest(data) == ORIGINAL[index]
    data[DRIVER] = (gfn_t4.DIR/DRIVER).read_text()
    # The paired worker retains its old "grouped" slot name. It now loads
    # the same plan twice and compiles the filtered join in its own namespace.
    join = filtered(data["gfn_family_four_wave.cuh"])
    data[trio.GROUPED] = _replace(join, "namespace four_wave {", """namespace grouped_wave {
using four_wave::inverse128;
using four_wave::tag;
using four_wave::confirm;""")
    data["grouped.hex"] = data["wave.hex"]
    data.pop(trio.ROOTS)
    header = trio.prior.HEADER
    data[header] = _replace(data[header], "constexpr W grouped_hash = 11167955363428011766ULL;",
                            "constexpr W grouped_hash = wave_hash;")
    return data


def configuration(index):
    original = trio.configuration(index)

    class Trial(original):
        name = f"gfn-family-four-filter-{index}"
        driver = DRIVER
        files = tuple(f for f in original.files if f != trio.ROOTS)+(DRIVER,)
        identity = dict(original.identity, calibration=name, ladders=[159, 159], bitmap=[8, 8, 16])

        @staticmethod
        def payload():
            return payload(index)

    return Trial


def preflight(trial, data):
    import gfn_family_four_filter_model as model
    from gfn_family_four_trio_score import self_test
    from gfn_family_four_wave_preflight import BUILTINS, HOST, RUNTIME, DIGEST, windows

    assert data["wave.hex"] == data["grouped.hex"]
    assert sha256(bytes.fromhex(data["wave.hex"])).hexdigest() == DIGEST
    assert len({start for panel in (8, 9) for _, start, _ in windows(panel)}) == 32
    model.main()
    self_test()
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name, body in data.items():
            (folder/name).write_text(body)
        check = f"""
from gfn_discovery_grid_case import RUN
from gfn_family_four_filter import configuration
trial = configuration(RUN)
assert trial.files == {trial.files!r} and trial.identity == {trial.identity!r}
assert trial.driver == {DRIVER!r} and trial.success == {trial.success!r}
assert trial.build("g++-13", False) == {trial.build("g++-13", False)!r}
"""
        run([sys.executable, "-B", "-E", "-S", "-c", check], cwd=folder, check=True, timeout=10)
        (folder/"cuda_runtime.h").write_text(RUNTIME+HOST+BUILTINS)
        run(["/opt/homebrew/opt/llvm@22/bin/clang++", "-std=c++17", "-I.", "-x", "cuda",
             "--cuda-gpu-arch=sm_75", "-nocudainc", "-nocudalib", "-include", "cuda_runtime.h",
             "-fsyntax-only", trio.prior.UNIT], cwd=folder, check=True, timeout=30)
        trio.serial(folder, data)
    print("Verified isolated filter worker, sm_75 syntax and control triples")


def outcomes(text):
    return [row.rsplit(" ", 1)[0] for row in text.splitlines() if row.startswith("TRIAL ")]


def evaluate(report, index):
    from gfn_family_four_trio_score import verify as score

    with redirect_stdout(None):
        result = score(report, index)
    rows = outcomes(report["trial"])
    assert len(rows) == 141
    if index == 0:
        archived = (gfn_t4.DIR/"gfn_family_four_trio.txt").read_bytes()
        assert sha256(archived).hexdigest() == ARCHIVED
        assert rows == outcomes(archived.decode())
        print("All 141 archived trial records match after removing times")
    ratios = result["ratios"]
    mhz, temperatures = zip(*result["sensors"], strict=True)
    print("MHz, Celsius, any below 74 C", min(mhz), max(mhz), min(temperatures),
          max(temperatures), result["cold"])
    print("Active blocks, local bytes", result["active"], result["local"])
    print("Arms incumbent, one-bit, three-bit. Scored seconds", *result["totals"])
    print("Checks per arm", *result["checks"])
    print("Three-bit paired wins vs one-bit", result["wins"][1])
    for key, value in sorted(ratios.items()):
        print(key.replace("159-first", "one-first").replace("grouped-first", "three-first"),
              "three-bit / one-bit", round(value, 9))
    passed = (result["two_blocks"] and max(result["local"][-2:]) == 0
              and result["wins"][1] >= 24 and ratios["all"] <= Decimal("0.99")
              and all(ratios[key] < 1 for key in ("half0", "half1", "159-first", "grouped-first")))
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
    assert report["source"] == {k: sha256(v.encode()).hexdigest() for k,v in data.items()}
    print("Report, billed CU", entry["report_sha256"], ledger["metered"])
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
    if args.verify:
        return verify(trial, args.verify, index, data)
    preflight(trial, data)
    if args.run:
        from gfn_inverse_t4 import run_free

        gfn_t4.require(args.run == digest, "source changed since preflight")
        trial.payload = staticmethod(lambda: data)
        report = run_free(trial)
        return verify(trial, report["attempt"], index, data)


if __name__ == "__main__":
    main()
