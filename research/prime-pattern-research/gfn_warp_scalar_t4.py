"""Run the named-register GFN warp comparison on one supervised free T4."""

from argparse import ArgumentParser
from pathlib import Path
import sys

import gfn_t4
import gfn_warp_t4 as warp


DRIVER = Path(__file__).name


def configuration(point):
    original = warp.configuration(point)

    class Trial(original):
        name = "gfn-warp-scalar-"+point
        driver = DRIVER
        files = (*original.files, DRIVER)
        identity = dict(original.identity, calibration=name)

        @staticmethod
        def payload():
            import gfn_rounded
            import gfn_warp_scalar

            data = original.payload()
            data[DRIVER] = (gfn_t4.DIR/DRIVER).read_text()
            baseline = gfn_rounded.layout()
            layout = warp.combined_layout(baseline, gfn_warp_scalar.layout())
            if layout == data[gfn_rounded.LAYOUT]:
                raise ValueError("scalar warp branch duplicates the array kernel")
            data[gfn_rounded.LAYOUT] = layout
            return data

    return Trial


if __name__ == "__main__":
    if "--remote" in sys.argv:
        from gfn_dither_case import POINT
        gfn_t4.main(configuration(POINT), __doc__)
    else:
        from gfn_inverse_t4 import run_free

        parser = ArgumentParser(description=__doc__, allow_abbrev=False)
        parser.add_argument("--point", choices=warp.grid.CASES, required=True)
        mode = parser.add_mutually_exclusive_group()
        mode.add_argument("--run", action="store_true", help="run one supervised free T4 trial")
        mode.add_argument("--status", action="store_true", help="read the Colab usage meter")
        mode.add_argument("--verify", nargs="?", const="", metavar="ATTEMPT")
        args = parser.parse_args()
        trial = configuration(args.point)
        if args.run:
            run_free(trial)
        else:
            sys.argv[1:] = []
            if args.status:
                sys.argv.append("--status")
            if args.verify is not None:
                sys.argv.extend(["--verify", args.verify])
            gfn_t4.main(trial, __doc__)
