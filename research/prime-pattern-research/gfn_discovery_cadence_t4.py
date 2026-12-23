"""Replicate the full-interval comparison with equal event counts on one free T4."""

from argparse import ArgumentParser
from pathlib import Path
import sys

import gfn_discovery_match_t4 as match
import gfn_discovery_ordinary_t4 as ordinary
import gfn_t4


DRIVER = Path(__file__).name
CONVERSION = "gfn_discovery_continuous_boundary.cuh"
ADDED = (DRIVER, CONVERSION, "gfn_discovery_boundary.cuh", "gfn_discovery_boundary_tables.h")
INTERFACE = """#pragma once
namespace cadence {
void prepare();
void begin(int round, int phase);
void measure(int round, int phase, char arm);
void finish();
double clock_ms();
}
"""
GROUPS = """    cadence::prepare();
    GpuSensor sensor;
    for (int round=0; round<6; ++round) {
        for (int phase=0; phase<2; ++phase) {
            Phase& current = phase ? plain : mixed;
            cadence_group(current,boundary,snapshot(phase,0),snapshot(phase,1),round,phase,sensor);
        }
    }
    cadence::finish();
"""


def configuration(point):
    parent = ordinary.configuration(point)

    class Trial(parent):
        name = "gfn-discovery-cadence-four"
        driver = DRIVER
        files = (*parent.files, *ADDED)
        identity = dict(parent.identity, calibration=name)
        success = "PASS DISCOVERY CADENCE"
        window = 780

        @staticmethod
        def payload():
            import gfn_discovery_continuous_t4 as connected
            from gfn_discovery_continuous_receipt import MANIFEST
            from gfn_discovery_ordinary_receipt import MANIFESTS
            from gfn_five_sources import _replace

            data = parent.payload()
            source = connected.Trial.payload()
            gfn_t4.require(match.manifest(data) in MANIFESTS[point], "control source drift")
            gfn_t4.require(match.manifest(source) == MANIFEST, "checkpoint source drift")
            for key in (*connected.COMPUTE, *connected.CHECKPOINT, CONVERSION):
                if key in data and key not in (connected.HEADER, match.PREPARE):
                    gfn_t4.require(data[key] == source[key], "inconsistent source "+key)
                data[key] = source[key]
            data[DRIVER] = (gfn_t4.DIR/DRIVER).read_text()
            data[match.UNIT] = (gfn_t4.DIR/"gfn_discovery_cadence.cu").read_text()
            data[match.API] = INTERFACE
            data["gfn_warp_cross.cuh"] = (gfn_t4.DIR/"gfn_discovery_cadence_control.cuh").read_text()
            common = "gfn_pair_common.cuh"
            data[common] = _replace(data[common], "count(phase ? 384 : 396)",
                                    "count(phase ? 384+(index==3) : 396)")
            soak = "gfn_warp_soak.cuh"
            body = _replace(data[soak], "if (block==3) copy_image(snapshot(phase,0)",
                            "if (block==0) copy_image(snapshot(phase,0)")
            start = body.index("    parity_match::prepare();")
            end = body.index("    check(cudaFree(storage));", start)
            data[soak] = body[:start]+GROUPS+body[end:]
            unit = "gfn_pair_trial.cu"
            data[unit] = _replace(data[unit], parent.success, Trial.success)
            return data

    return Trial


def preflight():
    from tempfile import TemporaryDirectory
    from gfn_discovery_match_preflight import check
    from gfn_discovery_continuous_receipt import check_prefix

    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        (folder/"sys").mkdir()
        (folder/"sys/random.h").write_text("#pragma once\n")
        check(folder, "four", driver=configuration, parity_kernels=20)
        check_prefix((folder/"parity_schedule.h").read_text())


def main():
    if not __debug__:
        raise RuntimeError("enable trial and receipt checks")
    trial = configuration("four")
    if "--remote" in sys.argv:
        return gfn_t4.main(trial, __doc__)
    cli = ArgumentParser(description=__doc__, allow_abbrev=False)
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument("--status", action="store_true")
    mode.add_argument("--verify", metavar="ATTEMPT")
    mode.add_argument("--run", action="store_true")
    args = cli.parse_args()
    if args.status:
        return gfn_t4.main(trial, __doc__)
    if not args.run and not args.verify:
        return preflight()
    from gfn_discovery_cadence_receipt import MANIFEST, verify

    if args.verify:
        return verify(args.verify)
    from gfn_inverse_t4 import run_free

    data, _ = gfn_t4.package(gfn_t4.supervisor(trial))
    gfn_t4.require(match.manifest(data) == MANIFEST, "unregistered cadence trial")
    trial.payload = staticmethod(lambda: data)
    report = run_free(trial)
    return verify(report["attempt"])


if __name__ == "__main__":
    main()
