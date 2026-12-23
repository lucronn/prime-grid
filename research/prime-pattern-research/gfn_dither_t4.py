"""Build the supervised T4 comparison of the six-field and two eleven-field kernels."""

from argparse import ArgumentParser
from pathlib import Path
import sys

import gfn_t4


DRIVER = Path(__file__).name
POINTS = {"high": 3_536_515_844, "low": 3_256_033_660}
LOCAL = (DRIVER, gfn_t4.DRIVER, "gfn_tail.cu", "gfn_tail.cuh", "gfn_dither_trial.cu",
         "gfn_dither_transform.cuh", "gfn_dither_carry.cuh", "gfn_dither_refresh.cuh",
         "gfn_dither_equivalent.cpp")


def configuration(point):
    d = POINTS[point]
    reverse = int(point == "low")

    class Trial(gfn_t4.Trial):
        name = "gfn-dither-"+point
        driver = DRIVER
        files = (*LOCAL,*gfn_t4.QUARTET,gfn_t4.SCHEDULE,"gfn_dither_plan.h",
                 "gfn_refresh_plan.h","gfn_dither_case.py")
        identity = {"calibration":name,"odd":d,"reverse":reverse,"witness":3}
        # Allow for 16 independently verified blocks and the final report poll.
        window = 210
        success = "PASS DITHER"

        @staticmethod
        def payload():
            import gfn_dither_device
            import gfn_dither_refresh
            from gfn_packed_sources import adapt

            base = gfn_t4.DIR
            archive = base.parent/"eff-prime-search"
            data = {name:(archive/name).read_text() for name in gfn_t4.QUARTET}
            adapt(data,d)
            data.update({name:(base/name).read_text() for name in LOCAL})
            data["gfn_dither_plan.h"] = gfn_dither_device.header(d)
            data["gfn_refresh_plan.h"] = gfn_dither_refresh.header(d)
            data["gfn_dither_case.py"] = f"POINT = {point!r}\n"
            return data

        @staticmethod
        def build(compiler, local_gmp):
            command = gfn_t4.build(compiler,local_gmp)
            index = command.index(f"-DQUARTET_ODD={gfn_t4.ODD}")
            command[index:index+1] = [f"-DQUARTET_ODD={d}u",f"-DPACKED_D={d}u",
                                      f"-DDITHER_REVERSE={reverse}"]
            index = command.index("gfn_product.cu")
            command[index:index+2] = ["gfn_dither_trial.cu","quartet_validate.cpp",
                                      "quartet_lazy_validate.cpp","gfn_dither_equivalent.cpp"]
            return command

    return Trial


if __name__ == "__main__":
    if "--remote" in sys.argv:
        from gfn_dither_case import POINT
    else:
        parser = ArgumentParser(add_help=False)
        parser.add_argument("--point", choices=POINTS, default="high")
        args, sys.argv[1:] = parser.parse_known_args()
        POINT = args.point
    gfn_t4.main(configuration(POINT), __doc__)
