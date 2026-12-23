"""Prepare the T4 protected checkpoint and full transition experiment."""

from argparse import ArgumentParser
from pathlib import Path
import sys

import gfn_dither_t4 as prior
import gfn_t4


DRIVER = Path(__file__).name
EXTRA = (DRIVER, "gfn_dither_export_trial.cu", "gfn_dither_export.cuh")
GENERATED = ("gfn_dither_engines.cuh", "gfn_export_plan.h", "gfn_export_schedule.h")


def words(d):
    """Bound the top 3,197 bits after division by W, discarding common twos."""
    from gfn_packed_schedule import divisor, prefix

    low = high = d
    for _ in range(23):
        low *= low
        high *= high
        drop = max(0, high.bit_length()-3584)
        low >>= drop
        high = -(-high >> drop)
    w = divisor(d)
    low, high = low//w, -(-high//w)
    drop = low.bit_length()-3197
    first = low >> drop
    if first != high >> drop or first >> (3197-413) != prefix(d):
        raise ArithmeticError("inconsistent high exponent bits")
    return [(first >> (48*j)) & ((1<<48)-1) for j in reversed(range(66))]


def configuration(point):
    original = prior.configuration(point)
    d = original.identity["odd"]

    class Trial(original):
        name = "gfn-export-"+point
        driver = DRIVER
        files = (*[x for x in original.files if x != "gfn_dither_trial.cu"], *EXTRA, *GENERATED)
        identity = dict(original.identity, calibration=name)
        success = "PASS EXPORT"

        @staticmethod
        def payload():
            import gfn_dither_export

            data = original.payload()
            source = data.pop("gfn_dither_trial.cu")
            engines, _ = source.split("struct Phase {")
            data["gfn_dither_engines.cuh"] = engines+"} // namespace dither_trial\n"
            data.update({name: (gfn_t4.DIR/name).read_text() for name in EXTRA})
            data["gfn_export_plan.h"] = gfn_dither_export.header(d)
            values = ",\n    ".join(f"0x{x:012X}ULL" for x in words(d))
            data["gfn_export_schedule.h"] = "constexpr uint64_t mixed_words[66] = {\n    "+values+"\n};\n"
            return data

        @staticmethod
        def build(compiler, local_gmp):
            command = original.build(compiler, local_gmp)
            command[command.index("gfn_dither_trial.cu")] = "gfn_dither_export_trial.cu"
            return command

    return Trial


if __name__ == "__main__":
    if "--remote" in sys.argv:
        from gfn_dither_case import POINT
    else:
        parser = ArgumentParser(add_help=False)
        parser.add_argument("--point", choices=prior.POINTS, default="high")
        args, sys.argv[1:] = parser.parse_known_args()
        POINT = args.point
    gfn_t4.main(configuration(POINT), __doc__)
