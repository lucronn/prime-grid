"""Time the original ring against the centered middle and columns on a free T4."""

from argparse import ArgumentParser
from pathlib import Path
import sys

import gfn_skip_compact_t4 as previous
import gfn_t4


DRIVER = Path(__file__).name


def configuration(point):
    prior = previous.configuration(point)

    class Trial(prior):
        name = "gfn-carry-join-"+point
        driver = DRIVER
        files = (*prior.files, DRIVER)
        identity = dict(prior.identity, calibration=name)
        success = "PASS CARRY JOIN"

        @staticmethod
        def payload():
            from gfn_carry_mid_ptx import sources, LAYOUT
            from gfn_five_sources import _replace

            data = prior.payload()
            old = sources("control", point)
            new = sources("both", point)
            assert old.keys() == new.keys()
            assert {key for key in old if old[key] != new[key]} == {LAYOUT}

            def integrate(headers):
                return headers[LAYOUT].replace("pair_transform", "skip_transform").replace(
                    "oriented", "skip_oriented")

            assert data["gfn_skip_transform.cuh"] == integrate(old)
            data["gfn_skip_transform.cuh"] = integrate(new)
            data[DRIVER] = (gfn_t4.DIR/DRIVER).read_text()
            unit = "gfn_pair_trial.cu"
            data[unit] = _replace(data[unit], prior.success, Trial.success)
            return data

    return Trial


if __name__ == "__main__":
    if "--remote" in sys.argv:
        from gfn_dither_case import POINT

        gfn_t4.main(configuration(POINT), __doc__)
    else:
        cli = ArgumentParser(description=__doc__, allow_abbrev=False)
        cli.add_argument("--point", choices=("one", "four"), required=True)
        mode = cli.add_mutually_exclusive_group(required=True)
        mode.add_argument("--run", action="store_true")
        mode.add_argument("--status", action="store_true")
        mode.add_argument("--verify", metavar="ATTEMPT")
        args = cli.parse_args()
        trial = configuration(args.point)
        if args.run:
            from gfn_carry_join_replay import MANIFESTS
            from gfn_inverse_t4 import run_free
            from gfn_warp_replay import source_manifest

            gfn_t4.require(source_manifest(trial)[1] in MANIFESTS[args.point], "unexpected centered trial")
            run_free(trial)
        else:
            sys.argv[1:] = ["--status"] if args.status else ["--verify", args.verify]
            gfn_t4.main(trial, __doc__)
