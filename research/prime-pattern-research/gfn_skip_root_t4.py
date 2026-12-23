"""Compare the scaled inverse and shifted quotient with the original ring on a free T4."""

from argparse import ArgumentParser
from pathlib import Path
import sys

import gfn_skip_slope_t4 as slope
import gfn_t4


DRIVER = Path(__file__).name


def configuration(point):
    prior = slope.configuration(point)

    class Trial(prior):
        name = "gfn-skip-root-"+point
        driver = DRIVER
        files = (*prior.files, DRIVER)
        identity = dict(prior.identity, calibration=name)
        success = "PASS SKIP ROOT"

        @staticmethod
        def payload():
            from gfn_five_sources import _replace
            from gfn_skip_root_lift import sources

            data = prior.payload()
            before = sources("row", point)
            after = sources("combined", point)
            changed = {"gfn_pair_transform.cuh", "gfn_dither_carry.cuh", "gfn_dither_plan.h"}
            assert {name for name in after if after[name] != before[name]} == changed

            def rename(source):
                for old, new in (("pair_transform", "skip_transform"), ("oriented", "skip_oriented"),
                                 ("dither_carry", "skip_carry"), ("dither_plan", "skip_plan")):
                    source = source.replace(old, new)
                return source

            for name in changed:
                target = rename(name)
                assert data[target] == rename(before[name])
                data[target] = rename(after[name])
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
            from gfn_skip_root_replay import MANIFESTS
            from gfn_warp_replay import source_manifest

            gfn_t4.require(source_manifest(trial)[1] in MANIFESTS[args.point], "unexpected root trial")
            run_free(trial)
        else:
            sys.argv[1:] = ["--status"] if args.status else ["--verify", args.verify]
            gfn_t4.main(trial, __doc__)
