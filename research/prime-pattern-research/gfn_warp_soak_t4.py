"""Replay audited GFN blocks continuously in a supervised free T4 comparison."""

from argparse import ArgumentParser
from pathlib import Path
import sys

import gfn_t4
import gfn_warp_scalar_t4 as scalar


DRIVER = Path(__file__).name
SOAK = "gfn_warp_soak.cuh"


def harness(source):
    """Share the signed pilot's actual timer, block order and independent audits."""
    from gfn_five_sources import _replace

    # Extract just the timed slice loop so the same calls run on both paths.
    start = source.index("        // Each arm visits each slot twice.")
    end = source.index("        audit(b,interval,block);", start)
    loop = source[start:end]
    direction = "        const bool reverse = (block&1)^phase^(interval==2)^DITHER_REVERSE;\n"
    loop = _replace(loop, direction, "")
    loop = loop[loop.index("        constexpr int orders"):]
    loop = _replace(loop, "const int row = reverse ? 5-slice : slice;",
                    "const int row = ((reverse ? 5-slice : slice) + 2*(round%3)) % 6;")
    source = source[:start]+direction+"        timed_slices(plan,reverse);\n"+source[end:]
    source = _replace(source, "};\n\nvoid run() {", """
    void timed_slices(const Block& plan, bool reverse, int round=0) {
"""+loop+"""    }
};

#include "gfn_warp_soak.cuh"

void run() {""")
    start = source.index("    for (int block=0; block<4; ++block) {")
    end = source.index("    check(cudaFree(roots));", start)
    return source[:start]+"    soak(mixed,plain,b);\n"+source[end:]


def configuration(point):
    original = scalar.configuration(point)

    class Trial(original):
        name = "gfn-warp-soak-"+point
        driver = DRIVER
        files = (*original.files, DRIVER, SOAK)
        identity = dict(original.identity, calibration=name)
        success = "PASS SOAK"
        window = 390

        @staticmethod
        def payload():
            from gfn_five_sources import _replace

            data = original.payload()
            for name in (DRIVER, SOAK):
                data[name] = (gfn_t4.DIR/name).read_text()
            name = scalar.warp.HARNESS
            data[name] = harness(data[name])
            unit = "gfn_pair_trial.cu"
            data[unit] = _replace(data[unit], original.success, Trial.success)
            return data

    return Trial


if __name__ == "__main__":
    if "--remote" in sys.argv:
        from gfn_dither_case import POINT
        gfn_t4.main(configuration(POINT), __doc__)
    else:
        from gfn_inverse_t4 import run_free

        parser = ArgumentParser(description=__doc__, allow_abbrev=False)
        parser.add_argument("--point", choices=scalar.warp.grid.CASES, required=True)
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
