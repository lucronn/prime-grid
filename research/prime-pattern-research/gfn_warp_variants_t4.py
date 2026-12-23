"""Compare the dense carry and direct quartet against the named signed square."""

from argparse import ArgumentParser
from pathlib import Path
import sys

import gfn_t4
import gfn_warp_soak_t4 as soak


DRIVER = Path(__file__).name
HARNESS = "gfn_warp_variants.cuh"
DENSE = "gfn_dense_carry.cuh"
QUAD = "gfn_quad_carry.cuh"
PLAN = "gfn_quad_plan.h"


def timers(source):
    """Retain the reference timing, phase selection and rotated slice orders."""
    from gfn_five_sources import _replace

    start = source.index("    void measure(Boundary&")
    end = source.index('\n};\n\n#include "gfn_warp_soak.cuh"', start)
    body = _replace(source[start:end], "const double six = plan.measure(state.six);",
                    "const double six_ms = plan.measure(six);")
    body = _replace(body, "plan.triples,six);", "plan.triples,six_ms);")
    for previous, current in (("state.paired", "dense"), ("rounded", "paired"), ("warp", "quartet")):
        body = _replace(body, f"measure_slice({previous})", f"measure_slice({current})")
    return body+"\n"


def snapshots(source):
    """Save and verify three signed images with no unsigned parity channel."""
    from gfn_five_sources import _replace

    source = _replace(source, "    uint8_t* parity;\n", "")
    source = _replace(source, """    auto& engine = phase.state.paired;
    return {engine.input,phase.rounded.input,phase.warp.input,engine.parity};""",
                      "    return {phase.dense.input,phase.paired.input,phase.quartet.input};")
    source = _replace(source, "    if (i<size && actual.parity[i]!=expected.parity[i]) mismatch |= 8u;\n", "")
    source = _replace(source, "    check(cudaMemcpy(dst.parity,src.parity,size,cudaMemcpyDeviceToDevice));\n", "")
    source = _replace(source, "const char* message) {", "const char* message, U expected_mask=0) {")
    source = _replace(source, "require(mismatch==0,message);", "require(mismatch==expected_mask,message);")
    source = _replace(source, "3*words+size/sizeof(U)", "3*words")
    source = _replace(source, """first+2*words,
                         reinterpret_cast<uint8_t*>(first+3*words)""", "first+2*words")
    for old, new in (("paired", "dense"), ("rounded", "paired"), ("warp", "quartet")):
        source = _replace(source, f"    U* {old};", f"    U* {new};")
        for name in ("actual", "expected", "dst", "src"):
            source = _replace(source, f"{name}.{old}", f"{name}.{new}")
    return source


def configuration(point):
    original = soak.configuration(point)
    warp = soak.scalar.warp

    class Trial(original):
        name = "gfn-warp-variants-"+point
        driver = DRIVER
        files = (*original.files, DRIVER, HARNESS, DENSE, QUAD, PLAN)
        identity = dict(original.identity, calibration=name)
        success = "PASS VARIANTS"
        window = 390

        @staticmethod
        def payload():
            from gfn_five_sources import _replace
            import gfn_warp_dense
            import gfn_warp_quartet
            import gfn_warp_scalar

            data = original.payload()
            for name in (DRIVER, HARNESS):
                data[name] = (gfn_t4.DIR/name).read_text()
            data[warp.HARNESS] = timers(data[warp.HARNESS])
            data[soak.SOAK] = snapshots(data[soak.SOAK])
            data["gfn_pair_transform.cuh"] = warp.combined_layout(
                gfn_warp_scalar.layout(), gfn_warp_quartet.layout())

            # The paired and dense plans are included in their own namespaces.
            # The direct quartet uses different initial recovery coefficients.
            signed = data["gfn_pair_carry.cuh"]
            if "#pragma once" in data["gfn_pair_plan.h"]:
                raise ValueError("the shared signed plan must support inclusion in both namespaces")
            dense = gfn_warp_dense.carry_source(signed)
            data[DENSE] = dense.replace("namespace pair_carry", "namespace dense_carry")
            quartet = signed.replace("namespace pair_carry", "namespace quad_carry")
            data[QUAD] = _replace(quartet, '"gfn_pair_plan.h"', f'"{PLAN}"')
            shift, d, _ = warp.grid.CASES[point]
            data[PLAN] = gfn_warp_quartet.plan(d, shift)
            unit = "gfn_pair_trial.cu"
            code = _replace(data[unit], '#include "gfn_pair_carry.cuh"',
                            f'#include "gfn_pair_carry.cuh"\n#include "{DENSE}"\n#include "{QUAD}"')
            code = _replace(code, f'#include "{warp.HARNESS}"', f'#include "{HARNESS}"')
            data[unit] = _replace(code, original.success, Trial.success)
            return data

    return Trial


if __name__ == "__main__":
    if "--remote" in sys.argv:
        from gfn_dither_case import POINT
        gfn_t4.main(configuration(POINT), __doc__)
    else:
        from gfn_inverse_t4 import run_free

        parser = ArgumentParser(description=__doc__, allow_abbrev=False)
        parser.add_argument("--point", choices=soak.scalar.warp.grid.CASES, required=True)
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
