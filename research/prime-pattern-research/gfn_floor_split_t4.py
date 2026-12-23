"""Compare the original T4 ring with split columns and a weighted compact carry together."""

from argparse import ArgumentParser
from pathlib import Path
import sys

import gfn_floor_interval_t4 as control
import gfn_t4


DRIVER = Path(__file__).name


def configuration(point):
    ordinary = control.configuration(point)

    class Trial(ordinary):
        name = "gfn-floor-split-"+point
        driver = DRIVER
        files = (*ordinary.files, DRIVER)
        identity = dict(ordinary.identity, calibration=name)
        success = "PASS FLOOR SPLIT"

        @staticmethod
        def payload():
            import gfn_floor_compact as compact
            from gfn_five_sources import _replace

            data = ordinary.payload()
            data[DRIVER] = (gfn_t4.DIR/DRIVER).read_text()
            weighted, _ = compact.generate(point)
            header = weighted[compact.SPLIT_HEADER]
            data[control.FLOOR_RING] = header.replace("namespace split", "namespace floor_ring").replace(
                "pair_transform::oct_detail", "pair_transform::floor_detail")

            # Keep the original segment and the split launch geometry, including
            # its dynamic shared allocation and occupancy checks for both powers.
            source = weighted[control.SEGMENT]
            start = source.index("double split_slice(")
            paired = source[start:].replace("split::", "floor_ring::")
            paired = _replace(paired, "double split_slice(", "double floor_slice(")
            paired = _replace(paired, "pair_transform::oct_detail", "pair_transform::floor_detail")
            paired = _replace(paired, "oct_carry::launch", "floor_carry::launch")
            data[control.SEGMENT] = source[:start]+paired
            harness = "gfn_warp_variants.cuh"
            data[harness] = _replace(data[harness], "    floor_resources();",
                                     "    split_resource<1>();\n    split_resource<3>();")
            unit = "gfn_pair_trial.cu"
            data[unit] = _replace(data[unit], ordinary.success, Trial.success)
            return data

    return Trial


if __name__ == "__main__":
    if "--remote" in sys.argv:
        from gfn_dither_case import POINT
        gfn_t4.main(configuration(POINT), __doc__)
    else:
        parser = ArgumentParser(description=__doc__, allow_abbrev=False)
        parser.add_argument("--point", choices=("one", "four"), required=True)
        mode = parser.add_mutually_exclusive_group()
        mode.add_argument("--run", action="store_true", help="one supervised free T4")
        mode.add_argument("--status", action="store_true", help="read Colab usage only")
        mode.add_argument("--verify", nargs="?", const="", metavar="ATTEMPT")
        args = parser.parse_args()
        trial = configuration(args.point)
        if args.run:
            from gfn_floor_interval_replay import SPLIT_MANIFESTS
            from gfn_inverse_t4 import run_free
            from gfn_warp_replay import source_manifest

            _, digest = source_manifest(trial)
            gfn_t4.require(digest in SPLIT_MANIFESTS[args.point], "unexpected weighted split source")
            run_free(trial)
        else:
            sys.argv[1:] = ["--status"] if args.status else []
            if args.verify is not None:
                sys.argv[1:] = ["--verify", args.verify]
            gfn_t4.main(trial, __doc__)
