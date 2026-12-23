"""Package a live GFN trial, supervise one T4 or verify its receipt."""

from pathlib import Path

import gfn_t4


class Trial(gfn_t4.Trial):
    name = "gfn-live"
    driver = Path(__file__).name
    extra = (driver, "gfn_tail.cu", "gfn_tail.cuh", "gfn_live.cu", "gfn_live_io.h")
    files = (*gfn_t4.Trial.files, *extra)
    identity = {"calibration": name, "odd": gfn_t4.ODD}
    window = 145
    success = "PASS LIVE"

    @classmethod
    def payload(cls):
        data = super().payload()
        data.update({name: (gfn_t4.DIR/name).read_text() for name in cls.extra})
        return data

    @staticmethod
    def build(compiler, local_gmp):
        command = gfn_t4.build(compiler, local_gmp)
        command[command.index("gfn_product.cu")] = "gfn_live.cu"
        return command


if __name__ == "__main__":
    gfn_t4.main(Trial, __doc__)
