"""Compare the direct rectangular carry with the original ring on a free T4."""

from argparse import ArgumentParser
from pathlib import Path
import sys

import gfn_skip_weave_t4 as weave
import gfn_t4


DRIVER = Path(__file__).name


def configuration(point):
    prior = weave.configuration(point)

    class Trial(prior):
        name = "gfn-skip-direct-"+point
        driver = DRIVER
        files = (*prior.files, DRIVER)
        identity = dict(prior.identity, calibration=name)
        success = "PASS SKIP DIRECT"

        @staticmethod
        def payload():
            import gfn_skip_direct as direct
            from gfn_five_sources import _replace

            data = prior.payload()
            old = direct.weave.sources("inverse", point)
            new = direct.sources(direct.SELECTED, point)
            changed = {direct.CARRY: "gfn_skip_carry.cuh",
                       direct.front.LAYOUT: "gfn_skip_transform.cuh",
                       direct.front.RING: "gfn_skip_ring.cuh"}
            assert old.keys() == new.keys()
            assert {name for name in new if old[name] != new[name]} == set(changed)

            def integrated(body):
                for before, after in (("pair_transform", "skip_transform"), ("oriented", "skip_oriented"),
                                      ("dither_carry", "skip_carry"), ("dither_plan", "skip_plan"),
                                      ("namespace ring", "namespace skip_ring")):
                    body = body.replace(before, after)
                return body

            for source, target in changed.items():
                assert data[target] == integrated(old[source])
                data[target] = integrated(new[source])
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
            from gfn_inverse_t4 import run_free
            from gfn_skip_direct_replay import MANIFESTS
            from gfn_warp_replay import source_manifest

            gfn_t4.require(source_manifest(trial)[1] in MANIFESTS[args.point], "unexpected direct trial")
            run_free(trial)
        else:
            sys.argv[1:] = ["--status"] if args.status else ["--verify", args.verify]
            gfn_t4.main(trial, __doc__)
