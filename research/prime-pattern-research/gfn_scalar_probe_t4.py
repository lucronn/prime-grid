"""Measure array and scalar column schedules with NVCC resource diagnostics."""

from pathlib import Path

import gfn_t4


class Trial(gfn_t4.Trial):
    name = "gfn-scalar-probe"
    driver = Path(__file__).name
    files = (driver, gfn_t4.DRIVER, "gfn_scalar_probe.cu", "gfn_dither_ntt.h",
             "gfn_dither_transform.cuh", "gfn_dither_columns.cuh", "gfn_dither_shuffle.cuh",
             "gfn_columns_scalar.cuh", "gfn_shuffle_scalar.cuh")
    identity = {"calibration": name}
    window = 100
    success = "PASS SCALAR"
    needs_gmp = False

    @classmethod
    def payload(cls):
        from gfn_dither_columns_t4 import deferred_transform

        data = {name:(gfn_t4.DIR/name).read_text() for name in cls.files}
        name = "gfn_dither_transform.cuh"
        data[name] = deferred_transform(data[name])
        return data

    @staticmethod
    def build(compiler, local_gmp):
        gfn_t4.require(compiler in gfn_t4.COMPILERS and not local_gmp, "unexpected probe build")
        return ["nvcc", "-ccbin", compiler, "-std=c++17", "-O3", "-arch=sm_75",
                "-Xptxas=-v", "-o", "check", "gfn_scalar_probe.cu"]


if __name__ == "__main__":
    gfn_t4.main(Trial, __doc__)
