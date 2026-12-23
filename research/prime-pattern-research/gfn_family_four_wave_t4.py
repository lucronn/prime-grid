"""Compare the fingerprint and fourth-power screens on a single supervised free T4."""

from argparse import ArgumentParser
from array import array
from contextlib import redirect_stdout
from decimal import Decimal
from hashlib import sha256
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import gfn_t4


DRIVER = Path(__file__).name
CASE = "gfn_discovery_grid_case.py"
UNIT = "gfn_discovery_grid.cu"
HEADER = "gfn_discovery_grid_plan.h"
TRIAL = "gfn_family_four_wave_trial.cuh"
FINGERPRINT = "gfn_discovery_fingerprint.cuh"
GATE = "gfn_progression_gate.cuh"
COMMON = (gfn_t4.DRIVER, HEADER, UNIT, "grid.hex", FINGERPRINT, GATE,
          "gfn_progression.cuh", "gfn_inverse_gate.cuh")
EXTRA = ("gfn_family_four_wave.cuh", "gfn_family_four_ops.cuh", "gfn_family_four_gate.cuh",
         "gfn_family_four_gate90.cuh")


def unit(source):
    """Keep the original Screen path and select the measured fingerprint kernel."""
    from gfn_five_sources import _replace

    begin = source.index("void load(Grid& data)")
    end = source.index("Big multiply(", begin)
    loader = source[begin:end].replace("load(Grid& data)", "load_wave(four_wave::Plan& data)")
    loader = loader.replace("sizeof(Grid)", "sizeof(four_wave::Plan)")
    loader = loader.replace("grid.hex", "wave.hex").replace("table_hash", "wave_hash")
    loader = loader.replace("grid ", "wave ")
    body = source[:end] + loader + source[end:]
    # Screen arm 1 is fingerprint. In this new comparison it is the control, indexed 0.
    body = _replace(body, "bits,Print(start),length,arm,r.masked",
                    "bits,Print(start),length,0u,r.masked")
    start = body.index("void trial()")
    stop = body.index("} // namespace", start)
    body = body[:start] + f'#include "{TRIAL}"\n' + body[stop:]
    return ('#include <utility>\n#include "gfn_family_four_wave.cuh"\n'
            + _replace(body, "PASS FINGERPRINT", "PASS FOUR WAVE"))


def payload(run):
    import gfn_family_four_wave as wave
    from gfn_discovery_fingerprint_host import PRIMARY, configuration, manifest, windows
    from gfn_discovery_grid_receipt import CONTROL_BITS
    from gfn_discovery_grid_reference import fold
    from gfn_family_square_host import passing
    from gfn_five_sources import _replace

    incumbent = configuration(0).payload()
    gfn_t4.require(manifest(incumbent) == PRIMARY, "incumbent changed")
    data = {name: incumbent[name] for name in COMMON}
    # The standalone join trims the incumbent gate for its tests. Keep both kernels here.
    extra = wave.headers(incumbent, fast=True)
    data.update({name: extra[name] for name in EXTRA})
    data[DRIVER] = (gfn_t4.DIR/DRIVER).read_text()
    data[TRIAL] = (gfn_t4.DIR/TRIAL).read_text()
    data[CASE] = f"RUN = {run}\n"
    data[UNIT] = unit(incumbent[UNIT])
    with TemporaryDirectory() as tmp:
        plan, _, _ = wave.graph.build(Path(tmp))
    data["wave.hex"] = plan.hex()
    starts = [1 << (20 if bits == 41 else bits-23) for bits in CONTROL_BITS]
    samples = ", ".join(f"{passing(start, 24)[1][0]}ULL" for start in starts)

    def schedule(index):
        return ",\n".join(f"{{{b}, {k}ULL, {arm}}}" for b, k, arm in windows(index))

    header = _replace(data[HEADER], schedule(0), schedule(8+run))
    data[HEADER] = (header + f"constexpr W wave_hash = {fold(array('I', plan))}ULL;\n"
                    + f"constexpr W samples[14] = {{{samples}}};\n")
    return data


def configuration(run):
    if run not in (0, 1):
        raise ValueError("Expected a primary or replication run")

    class Trial(gfn_t4.Trial):
        name = f"gfn-family-four-wave-{run}"
        driver = DRIVER
        files = (*COMMON, *EXTRA, DRIVER, CASE, TRIAL, "wave.hex")
        identity = {"calibration": name, "seed": 20261222581+8+run}
        window = 150
        success = "PASS FOUR WAVE"
        needs_gmp = False

        @staticmethod
        def build(compiler, local_gmp):
            gfn_t4.require(compiler in gfn_t4.COMPILERS and not local_gmp, "unexpected build")
            return ["nvcc", "-ccbin", compiler, "-std=c++17", "-O3", "-arch=sm_75",
                    "-Xptxas=-v", "-o", "check", UNIT]

        @staticmethod
        def payload():
            return payload(run)
    return Trial


def verify(trial, attempt, run):
    from gfn_family_four_wave_receipt import verify as assess
    from mersenne_guarded_replay import RACE

    runner = gfn_t4.supervisor(trial)
    folder = runner.latest(RACE/("cuda-"+trial.name), attempt)
    ledger = json.loads((folder/"budget.json").read_bytes())
    entry, = ledger["history"]
    assert entry["zero_balance"] is True and ledger["metered"] == 0
    with redirect_stdout(None):
        report = gfn_t4.inspect_run(folder, runner)
    assert report["source"] == {k: sha256(v.encode()).hexdigest() for k,v in trial.payload().items()}
    print("Released attempt, report digest", folder.name, entry["report_sha256"])
    print("Build, trial, lease seconds, checks, estimated and billed CU",
          report["build_seconds"], report["trial_seconds"], entry["released"]-entry["started"],
          len(entry["meter_checks"]), ledger["elapsed_estimate"], ledger["metered"])
    result = assess(report, run)
    print("Meets assumed width ratio", result["conservative"] <= Decimal("1.1880153"))
    return result


def main():
    if not __debug__:
        raise RuntimeError("Enable source and arithmetic checks")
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
    run = int(args.replication)
    trial = configuration(run)
    if args.status:
        sys.argv[1:] = ["--status"]
        return gfn_t4.main(trial, __doc__)
    if args.verify:
        return verify(trial, args.verify, run)

    from gfn_family_four_wave_preflight import preflight
    from gfn_discovery_match_t4 import manifest

    data, _ = gfn_t4.package(gfn_t4.supervisor(trial))
    digest = manifest(data)
    print("Manifest", digest)
    if args.run:
        gfn_t4.require(args.run == digest, "source changed after preflight")
    preflight(data, run)
    if args.run:
        from gfn_inverse_t4 import run_free

        trial.payload = staticmethod(lambda: data)
        report = run_free(trial)
        return verify(trial, report["attempt"], run)


if __name__ == "__main__":
    main()
