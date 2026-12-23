"""Matched T4 validation of the original and cyclic GFN carry schedules."""

from argparse import ArgumentParser
from pathlib import Path
import sys

import gfn_dither_export_t4 as prior
import gfn_t4

DRIVER = Path(__file__).name
TRIAL = "gfn_rotated_trial.cu"
EXTRA = (DRIVER, TRIAL, "gfn_rotated_probe.cuh", "gfn_rotated_carry.cuh")
ORIGINAL = "gfn_dither_export_trial.cu"


def trial_source(checkpoint):
    from gfn_five_sources import _replace

    root = gfn_t4.DIR
    columns = (root/"gfn_dither_columns_trial.cu").read_text()
    resource = columns[columns.index("template<class Kernel>"):columns.index("void resources()")]
    compare = columns[columns.index("__global__ void compare"):columns.index("template<int Layout>")]
    block = columns[columns.index("struct Block {"):columns.index("struct Phase {")]
    match = (root/"gfn_scalar_transition.cu").read_text()
    phase = match[match.index("struct Phase {"):match.index("void run()")]
    phase = _replace(phase, "Scalar branch", "Rotated branch")
    phase = _replace(phase, "        // Balance publication order too.",
                     '        require(identical(state.paired,branch,boundary.alarm),"block mismatch");\n'
                     "        // Balance publication order too.")
    phase = phase.replace("scalar", "rotated")
    body = match[match.index("    Phase mixed, plain;"):]
    body = _replace(body, "}\n} // namespace scalar_transition",
                    "    probe(plain.state.paired,plain.branch,boundary.alarm);\n"
                    "}\n} // namespace rotated_trial")
    body = body.replace("scalar_transition::run()", "rotated_trial::run()")
    return checkpoint + """
} // namespace checkpoint
#include "gfn_rotated_carry.cuh"

namespace rotated_trial {
using namespace checkpoint;
using Paired = dither_trial::Engine<true>;
""" + resource + compare + block + """
#include "gfn_rotated_probe.cuh"

struct Rotated : Paired {
    using Paired::Paired;
    void step(U multiplier) {
        dither_transform::square(input,work,tables.roots);
        rotated_carry::launch<true>(work,parity,tables.draws,input,next,multiplier);
        std::swap(parity,next);
        check(cudaGetLastError());
    }
};
""" + phase + """
void run() {
    resource(0,dither_carry::carry<true,1>,256);
    resource(1,dither_carry::carry<true,3>,256);
    resource(2,rotated_carry::carry<true,1>,256);
    resource(3,rotated_carry::carry<true,3>,256);
""" + body


def configuration(point):
    original = prior.configuration(point)

    class Trial(original):
        name = "gfn-rotated-"+point
        driver = DRIVER
        files = (*[x for x in original.files if x != ORIGINAL], *EXTRA)
        identity = dict(original.identity, calibration=name)
        success = "PASS TRANSITION"
        window = 210

        @staticmethod
        def payload():
            from gfn_rotated_carry import rotated, HEADER

            data = original.payload()
            checkpoint, _ = data.pop(ORIGINAL).split("template<class EngineType>\ndouble measure")
            data[TRIAL] = trial_source(checkpoint)
            data["gfn_rotated_carry.cuh"] = rotated(data[HEADER]).replace(
                "namespace dither_carry", "namespace rotated_carry")
            for name in (DRIVER, "gfn_rotated_probe.cuh"):
                data[name] = (gfn_t4.DIR/name).read_text()
            return data

        @staticmethod
        def build(compiler, local_gmp):
            command = original.build(compiler, local_gmp)
            command[command.index(ORIGINAL)] = TRIAL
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
