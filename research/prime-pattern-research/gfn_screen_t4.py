"""Package a GFN screening calibration, supervise one T4 or verify its receipt."""

from pathlib import Path

import gfn_t4


class Trial(gfn_t4.Trial):
    name = "gfn-screen"
    driver = Path(__file__).name
    files = (driver, gfn_t4.DRIVER, "gfn_screen.cu", "gfn_screen.cuh")
    identity = {"calibration": name}
    window = 120
    success = "PASS SCREEN"
    needs_gmp = False

    @classmethod
    def payload(cls):
        return {name: (gfn_t4.DIR/name).read_text() for name in cls.files}

    @staticmethod
    def build(compiler, local_gmp):
        gfn_t4.require(compiler in gfn_t4.COMPILERS and not local_gmp, "unexpected screen build")
        return ["nvcc", "-ccbin", compiler, "-std=c++17", "-O3", "-arch=sm_75",
                "-o", "check", "gfn_screen.cu"]


if __name__ == "__main__":
    gfn_t4.main(Trial, __doc__)
