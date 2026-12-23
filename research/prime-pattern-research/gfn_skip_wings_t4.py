"""Time the unconditional column exchange against the original ring on a free T4."""

from argparse import ArgumentParser
from pathlib import Path
import sys

import gfn_skip_root_t4 as root
import gfn_t4


DRIVER = Path(__file__).name


def configuration(point):
    prior = root.configuration(point)

    class Trial(prior):
        name = "gfn-skip-wings-"+point
        driver = DRIVER
        files = (*prior.files, DRIVER)
        identity = dict(prior.identity, calibration=name)
        success = "PASS SKIP WINGS"

        @staticmethod
        def payload():
            from gfn_five_sources import _replace
            from gfn_skip_wings import sources

            data = prior.payload()
            name = "gfn_pair_transform.cuh"
            target = "gfn_skip_transform.cuh"
            before = sources("combined", point)
            after = sources("wings", point)
            assert {k for k in after if after[k] != before[k]} == {name}

            def worker_header(source):
                return source.replace("pair_transform", "skip_transform").replace("oriented", "skip_oriented")

            gfn_t4.require(data[target] == worker_header(before[name]), "unexpected scaled inverse")
            data[target] = worker_header(after[name])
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
        mode.add_argument("--run", action="store_true", help="one supervised free T4")
        mode.add_argument("--status", action="store_true")
        mode.add_argument("--verify", metavar="ATTEMPT")
        args = cli.parse_args()
        trial = configuration(args.point)
        if args.run:
            from gfn_inverse_t4 import run_free
            from gfn_skip_wings_replay import MANIFESTS
            from gfn_warp_replay import source_manifest

            gfn_t4.require(source_manifest(trial)[1] in MANIFESTS[args.point], "unexpected wings trial")
            run_free(trial)
        else:
            sys.argv[1:] = ["--status"] if args.status else ["--verify", args.verify]
            gfn_t4.main(trial, __doc__)
