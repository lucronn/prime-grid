"""Time the compact parity row layout against the original generalized Fermat ring."""

from argparse import ArgumentParser
from pathlib import Path
import sys

import gfn_skip_interval_t4 as baseline
import gfn_t4


DRIVER = Path(__file__).name


def configuration(point):
    prior = baseline.configuration(point)

    class Trial(prior):
        name = "gfn-skip-slope-"+point
        driver = DRIVER
        files = (*prior.files, DRIVER)
        identity = dict(prior.identity, calibration=name)
        success = "PASS SKIP SLOPE"

        @staticmethod
        def payload():
            from gfn_five_sources import _replace
            from gfn_skip_slope_draws import midpoint_source
            from gfn_skip_slope_native import sources

            data = prior.payload()
            data[DRIVER] = (gfn_t4.DIR/DRIVER).read_text()
            native = sources("row_"+point)
            # The measured ring, reference steps and strict exits share one carry plan.
            for original, target in (("gfn_ring_kernel.cuh", baseline.KERNEL),
                                     ("gfn_dither_carry.cuh", "gfn_skip_carry.cuh"),
                                     ("gfn_dither_plan.h", "gfn_skip_plan.h")):
                source = native[original]
                for old, new in (("pair_transform", "skip_transform"), ("dither_carry", "skip_carry"),
                                 ("dither_plan", "skip_plan"), ("namespace ring", "namespace skip_ring")):
                    source = source.replace(old, new)
                data[target] = source
            common = "gfn_pair_common.cuh"
            data[common] = midpoint_source(data[common])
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
            from gfn_skip_slope_replay import MANIFESTS
            from gfn_warp_replay import source_manifest

            gfn_t4.require(source_manifest(trial)[1] in MANIFESTS[args.point], "unexpected compact trial")
            run_free(trial)
        else:
            sys.argv[1:] = ["--status"] if args.status else ["--verify", args.verify]
            gfn_t4.main(trial, __doc__)
