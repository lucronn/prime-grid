"""Compare the scalar shuffle with the protected paired eleven-field baseline."""

from argparse import ArgumentParser
from pathlib import Path
import sys

from gfn_dither_t4 import POINTS
import gfn_dither_columns_t4 as pilot
import gfn_t4


DRIVER = Path(__file__).name
TRIAL = "gfn_scalar_transition.cu"
EXTRA = (DRIVER, TRIAL, "gfn_shuffle_scalar.cuh")
COMMON = "gfn_scalar_common.cuh"


def configuration(point):
    original = pilot.configuration(point)
    d = original.identity["odd"]

    class Trial(original):
        name = "gfn-scalar-transition-"+point
        driver = DRIVER
        files = (*[x for x in original.files if x not in (pilot.TRIAL, "gfn_dither_columns.cuh")],
                 *EXTRA, COMMON)
        identity = dict(original.identity, calibration=name)
        success = "PASS TRANSITION"
        window = 210

        @staticmethod
        def payload():
            import gfn_dither_lazy_range

            data = original.payload()
            source = data.pop(pilot.TRIAL)
            del data["gfn_dither_columns.cuh"]
            # Reuse the exact bit selection, event timing and kernel resource queries.
            resource = source[source.index("template<class Kernel>"):source.index("void resources()")]
            block = source[source.index("struct Block {"):source.index("struct Phase {")]
            data[COMMON] = resource+block
            lazy = gfn_dither_lazy_range.sources(d)
            carry = lazy["gfn_dither_carry.cuh"].replace('"gfn_dither_plan.h"', '"gfn_column_plan.h"')
            gfn_t4.require(data["gfn_column_carry.cuh"] ==
                           carry.replace("namespace dither_carry", "namespace column_carry")
                           and data["gfn_column_plan.h"] == lazy["gfn_dither_plan.h"],
                           "range and benchmark plans differ")
            data.update({name:(gfn_t4.DIR/name).read_text() for name in EXTRA})
            return data

        @staticmethod
        def build(compiler, local_gmp):
            command = original.build(compiler, local_gmp)
            command[command.index(pilot.TRIAL)] = TRIAL
            return command

    return Trial


if __name__ == "__main__":
    if "--remote" in sys.argv:
        from gfn_dither_case import POINT
    else:
        parser = ArgumentParser(add_help=False)
        parser.add_argument("--point",choices=POINTS,default="high")
        args,sys.argv[1:] = parser.parse_known_args()
        POINT = args.point
    gfn_t4.main(configuration(POINT),__doc__)
