"""Run a matched T4 comparison of the clipped and packed two-term primary."""

from argparse import ArgumentParser
from pathlib import Path
import re
import sys

import gfn_compact_t4 as compact
import gfn_t4


DRIVER = Path(__file__).name
PACKED_FILES = ("quartet_radix.h", "quartet_carry.cuh", "quartet_lazy_carry.cuh",
                "quartet_schedule.h", "quartet_validate.cpp", "quartet_lazy_validate.cpp")
POINTS = {"high": ("clipped-three", 3_536_515_844), "low": ("clipped-three-low", 3_256_033_660)}


def packed_sources(d):
    """Give the second radix separate symbols and an independent GMP validator."""
    from gfn_packed_sources import adapt

    archive = gfn_t4.DIR.parent/"eff-prime-search"
    data = {name: (archive/name).read_text() for name in gfn_t4.QUARTET}
    adapt(data, d)
    result = {}
    for name in PACKED_FILES:
        source = data[name].replace("quartet_", "packed_").replace("QUARTET_ODD", "PACKED_D")
        source = re.sub(r"\b(verify_prefix|verify_equivalent|verify_result|carry_lazy|carry_square)\b",
                        r"packed_\1", source)
        result[name.replace("quartet_", "packed_")] = source
    return result


def configuration(point):
    key, packed = POINTS[point]
    clipped = compact.configuration(key)
    extra = (DRIVER, "gfn_grid_pair.cu", "gfn_packed_sources.py", "gfn_packed_schedule.py")
    packed_files = tuple(name.replace("quartet_", "packed_") for name in PACKED_FILES)

    class Pair(gfn_t4.Trial):
        name = "gfn-grid-pair-"+point
        driver = DRIVER
        files = (*clipped.files, *extra, *packed_files, "gfn_grid_case.py")
        identity = {**clipped.identity, "calibration": name, "packed": packed}
        window = 145
        success = "PASS GRID PAIR"

        @classmethod
        def payload(cls):
            data = clipped.payload()
            data.update({name: (gfn_t4.DIR/name).read_text() for name in extra})
            data.update(packed_sources(packed))
            data["gfn_grid_case.py"] = f"POINT = {point!r}\n"
            return data

        @staticmethod
        def build(compiler, local_gmp):
            command = clipped.build(compiler, local_gmp)
            command.insert(1, f"-DPACKED_D={packed}")
            command[command.index("gfn_compact.cu")] = "gfn_grid_pair.cu"
            index = command.index("quartet_validate.cpp")
            command[index:index] = ["packed_validate.cpp", "packed_lazy_validate.cpp"]
            return command

    return Pair


if __name__ == "__main__":
    if "--remote" in sys.argv:
        from gfn_grid_case import POINT
    else:
        parser = ArgumentParser(add_help=False)
        parser.add_argument("--point", choices=POINTS, default="high")
        args, sys.argv[1:] = parser.parse_known_args()
        POINT = args.point
    gfn_t4.main(configuration(POINT), __doc__)
