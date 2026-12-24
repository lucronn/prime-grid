"""Measure paired synthetic screening through 24 consecutive T4 sweeps."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from hashlib import sha256
import json
from pathlib import Path
from subprocess import run
import sys
from tempfile import TemporaryDirectory
from textwrap import indent

import gfn_family_four_deferred_t4 as previous
import gfn_t4


DRIVER = Path(__file__).name
BURN = 20
SWEEPS = 24
ORIGINAL = (
    "7ee61093d531921e02976bd47f67f261ad8ba7c0929040a124971a40ee9c2e94",
    "41c9a0d5676dcb45c92d6007f63578883c8e0d00363b1ce2d334e7071780e251",
)


def payload(index):
    from gfn_discovery_match_t4 import manifest

    data = previous.payload(index)
    assert manifest(data) == ORIGINAL[index]
    name = previous.prior.trio.TRIAL
    source = data[name]
    first = source.index("    U index = 0;", source.index("void trial()"))
    last = source.index('    std::printf("WALL', first)
    schedule = source[first:last]
    assert schedule.count("sensor.sample(") == 2 and "index==16" in schedule
    data[name] = (source[:first] + f"    for (int pass=0; pass<{SWEEPS}; ++pass) {{\n"
                  '        std::printf("SWEEP %d\\n",pass);\n'
                  + indent(schedule, "    ") + "    }\n" + source[last:])
    data[DRIVER] = (gfn_t4.DIR/DRIVER).read_text()
    return data


def configuration(index):
    base = previous.configuration(index)

    class Trial(base):
        name = f"gfn-family-four-deferred-warm-{index}"
        driver = DRIVER
        window = 390
        files = (*base.files, DRIVER)
        identity = dict(base.identity, calibration=name, sweeps=SWEEPS, preheat=BURN)

        @staticmethod
        def payload():
            return payload(index)

    return Trial


def preflight(trial, data, index):
    import gfn_family_four_deferred_warm_score as score
    from gfn_family_four_wave_preflight import BUILTINS, HOST, RUNTIME

    trio = previous.prior.trio
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name, body in data.items():
            (folder/name).write_text(body)
        check = f"""
from gfn_discovery_grid_case import RUN
from gfn_family_four_deferred_warm import configuration
trial = configuration(RUN)
assert RUN == {index} and trial.files == {trial.files!r}
assert trial.driver == {DRIVER!r} and trial.window == {trial.window}
assert trial.identity == {trial.identity!r} and trial.success == {trial.success!r}
assert trial.build("g++-13", False) == {trial.build("g++-13", False)!r}
"""
        run([sys.executable, "-B", "-E", "-S", "-c", check], cwd=folder, check=True, timeout=10)
        (folder/"cuda_runtime.h").write_text(RUNTIME+HOST+BUILTINS)
        run(["/opt/homebrew/opt/llvm@22/bin/clang++", "-std=c++17", "-I.", "-x", "cuda",
             "--cuda-gpu-arch=sm_75", "-nocudainc", "-nocudalib", "-include", "cuda_runtime.h",
             "-fsyntax-only", trio.prior.UNIT], cwd=folder, check=True, timeout=30)
        trio.serial(folder, data)
    score.self_test(index)
    print("Verified isolated worker, sm_75 build syntax and serialized controls")


def verify(trial, attempt, index, data):
    from gfn_family_four_deferred_warm_score import assess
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
    return assess(report, index)


def main():
    if not __debug__:
        raise RuntimeError("Enable all arithmetic and integrity checks")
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
