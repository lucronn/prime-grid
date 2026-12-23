"""Prepare a single supervised T4 comparison of the four column schedules."""

from argparse import ArgumentParser
from pathlib import Path
import sys

import gfn_dither_export_t4 as prior
import gfn_t4

DRIVER = Path(__file__).name
TRIAL = "gfn_dither_columns_trial.cu"
EXTRA = (DRIVER, TRIAL, "gfn_dither_columns.cuh", "gfn_dither_shuffle.cuh")
GENERATED = ("gfn_column_checkpoint.cuh", "gfn_column_carry.cuh", "gfn_column_plan.h")


def deferred_transform(source):
    # Retain the original column arithmetic, specializing just its final store.
    from gfn_five_sources import _replace

    anchor = "template<bool Wide, bool Inverse>\n__global__ void __launch_bounds__(512,2) columns"
    source = _replace(source, anchor, anchor.replace("bool Inverse", "bool Inverse, bool Deferred=false"))
    source = _replace(source, " = Inverse ? reduce(x[i],q) : x[i];",
                      " = Inverse && (Wide || !Deferred) ? reduce(x[i],q) : x[i];")
    source = _replace(source, "inline void square(", "template<bool Deferred=false>\ninline void square(")
    return _replace(source, "detail::columns<false,true><<<", "detail::columns<false,true,Deferred><<<")


def configuration(point):
    original = prior.configuration(point)
    d = original.identity["odd"]

    class Trial(original):
        name = "gfn-columns-"+point
        driver = DRIVER
        files = (*[x for x in original.files if x != "gfn_dither_export_trial.cu"], *EXTRA, *GENERATED)
        identity = dict(original.identity, calibration=name)
        success = "PASS COLUMNS"
        # Eight independent six-field comparisons per carry, plus protected exports.
        window = 240

        @staticmethod
        def payload():
            import gfn_dither_lazy
            from gfn_five_sources import _replace

            data = original.payload()
            source = data.pop("gfn_dither_export_trial.cu")
            checkpoint, _ = source.split("template<class EngineType>\ndouble measure")
            data["gfn_column_checkpoint.cuh"] = checkpoint+"} // namespace checkpoint\n"
            transform = "gfn_dither_transform.cuh"
            data[transform] = deferred_transform(data[transform])
            lazy = gfn_dither_lazy.sources(d)
            carry = _replace(lazy["gfn_dither_carry.cuh"], '"gfn_dither_plan.h"', '"gfn_column_plan.h"')
            data["gfn_column_carry.cuh"] = carry.replace("namespace dither_carry", "namespace column_carry")
            data["gfn_column_plan.h"] = lazy["gfn_dither_plan.h"]
            data.update({name: (gfn_t4.DIR/name).read_text() for name in EXTRA})
            return data

        @staticmethod
        def build(compiler, local_gmp):
            command = original.build(compiler, local_gmp)
            command[command.index("gfn_dither_export_trial.cu")] = TRIAL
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
