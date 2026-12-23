"""Supervised T4 comparison of the original and signed parity-free GFN square."""

from argparse import ArgumentParser
from pathlib import Path
import sys

import gfn_dither_export_t4 as prior
import gfn_t4

DRIVER = Path(__file__).name
TRIAL = "gfn_pair_trial.cu"
ORIGINAL = "gfn_dither_export_trial.cu"
LOCAL = (DRIVER, TRIAL, "gfn_oriented.cuh", "gfn_pair_transform.cuh", "gfn_dither_ntt.h")
GENERATED = ("gfn_pair_checkpoint.cuh", "gfn_pair_common.cuh", "gfn_pair_carry.cuh",
             "gfn_pair_plan.h", "gfn_pair_export.cuh", "gfn_pair_refresh.cuh",
             "gfn_pair_export_plan.h", "gfn_pair_refresh_plan.h")


def extras(d, checkpoint):
    from gfn_pair_connected import sources

    column = (gfn_t4.DIR/"gfn_dither_columns_trial.cu").read_text()
    resource = column[column.index("template<class Kernel>"):column.index("void resources()")]
    block = column[column.index("struct Block {"):column.index("struct Phase {")]
    draw = checkpoint[checkpoint.index("            auto* buffer"):checkpoint.index("            dither_refresh::launch")]
    common = resource+block+"""
double draw_table(Tables& tables) {
    return wall_ms([&] {
"""+draw+"""    });
}
"""
    data = {name:(gfn_t4.DIR/name).read_text() for name in LOCAL}
    data["gfn_pair_checkpoint.cuh"] = checkpoint+"} // namespace checkpoint\n"
    data["gfn_pair_common.cuh"] = common
    # Use the exact checked headers alongside the original ones in their own namespaces.
    for name, text in sources(d).items():
        for stem in ("dither_", "refresh_plan", "export_plan"):
            replacement = "pair_" if stem=="dither_" else "pair_"+stem
            text = text.replace("gfn_"+stem, "gfn_"+replacement)
            name = name.replace("gfn_"+stem, "gfn_"+replacement)
        for role in ("carry", "refresh", "export"):
            text = text.replace("dither_"+role, "pair_"+role)
        data[name] = text
    gfn_t4.require(set(data)==set(LOCAL+GENERATED), "incorrect signed payload")
    return data


def configuration(point):
    original = prior.configuration(point)
    d = original.identity["odd"]

    class Trial(original):
        name = "gfn-pair-"+point
        driver = DRIVER
        files = (*[x for x in original.files if x != ORIGINAL], *LOCAL, *GENERATED)
        identity = dict(original.identity, calibration=name)
        success = "PASS TRANSITION"
        window = 210

        @staticmethod
        def payload():
            data = original.payload()
            checkpoint, _ = data.pop(ORIGINAL).split("template<class EngineType>\ndouble measure")
            data.update(extras(d, checkpoint))
            return data

        @staticmethod
        def build(compiler, local_gmp):
            command = original.build(compiler, local_gmp)
            command[command.index(ORIGINAL)] = TRIAL
            command.insert(1, "-Xptxas=-v")
            return command

    return Trial


if __name__ == "__main__":
    if "--remote" in sys.argv:
        from gfn_dither_case import POINT
    else:
        parser = ArgumentParser(add_help=False)
        parser.add_argument("--point", choices=prior.prior.POINTS, default="high")
        args, sys.argv[1:] = parser.parse_known_args()
        POINT = args.point
    gfn_t4.main(configuration(POINT), __doc__)
