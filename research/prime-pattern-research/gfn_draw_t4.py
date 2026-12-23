"""Supervised T4 timing of three signed GFN checkpoint preparations."""

from pathlib import Path
import gfn_t4


D = 55_826_137_939
SHIFT = 4
SOURCE = "gfn_draw_trial.cu"
LOCAL = (Path(__file__).name, SOURCE, "gfn_draw_expand.cuh", gfn_t4.DRIVER)


def fixture():
    """Compute the exact draw threshold and all possible signed refresh residues."""
    from gfn_pair_boundary import (COFACTORS, FIELDS, PRODUCT, SCALE, SUBSET, center,
                                   initializer, nearest)
    from gfn_shift_four import ENDS

    assert D == ENDS[6]
    base = (D << SHIFT)**4
    digit = base//2+1
    weights = [center(digit*pow(m, -1, q), q) for m,q in zip(COFACTORS, SUBSET, strict=True)]
    k = nearest(sum(weights), 1 << 30)
    assert sum(a*m for a,m in zip(weights, COFACTORS, strict=True))-k*PRODUCT == digit
    fixed = sum(a*nearest(m*SCALE, base) for a,m in zip(weights, COFACTORS, strict=True))
    fixed -= k*nearest(PRODUCT*SCALE, base)
    assert 0 < fixed < SCALE
    step = SCALE//65536
    cut = (SCALE-fixed+step-1)//step
    assert 0 < cut < 65536
    assert all((fixed+i*step)//SCALE == int(i>=cut) for i in range(65536))

    def encode(x):
        return initializer(x*pow(2, -64, q) % q for q in FIELDS)

    cases = [initializer(encode(digit-out*base+i) for i in (-1,0,1)) for out in (0,1)]
    return f"""#pragma once
#include <stdint.h>
namespace fixture {{
constexpr uint32_t primes[11] = {initializer(FIELDS)};
constexpr uint32_t initial[11] = {encode(digit)};
constexpr uint32_t expected[2][3][11] = {initializer(cases)};
constexpr unsigned cut = {cut};
}}
"""


class Trial(gfn_t4.Trial):
    name = "gfn-draw-transfer"
    identity = dict(calibration=name, odd=D, shift=SHIFT)
    driver = LOCAL[0]
    files = (*LOCAL, "gfn_dither_refresh.cuh", "gfn_refresh_plan.h", "gfn_draw_input.h")
    needs_gmp = False
    success = "PASS DRAW"
    window = 110

    @staticmethod
    def payload():
        import gfn_pair_boundary as boundary

        boundary.bounds()
        data = {name:(gfn_t4.DIR/name).read_text() for name in LOCAL}
        data["gfn_draw_input.h"] = fixture()
        data["gfn_dither_refresh.cuh"] = boundary.refresh_source()
        data["gfn_refresh_plan.h"] = boundary.refresh_plan(D, shift=SHIFT)
        return data

    @staticmethod
    def build(compiler, local_gmp):
        gfn_t4.require(compiler in gfn_t4.COMPILERS and not local_gmp, "wrong drawing toolchain")
        return ["nvcc", "-ccbin", compiler, "-std=c++17", "-O3", "-arch=sm_75",
                "-Xptxas=-v", f"-DPACKED_D={D}ULL", SOURCE, "-o", "check"]


if __name__ == "__main__":
    gfn_t4.main(Trial, __doc__)
