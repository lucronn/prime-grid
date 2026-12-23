"""Package a GFN square-kernel comparison, supervise one T4 or verify its receipt."""

from pathlib import Path

import gfn_t4


class Trial(gfn_t4.Trial):
    name = "gfn-tail"
    driver = Path(__file__).name
    files = (driver, gfn_t4.DRIVER, "gfn_tail.cu", "gfn_tail.cuh",
             *gfn_t4.QUARTET, gfn_t4.SCHEDULE)
    identity = {"calibration": name, "odd": gfn_t4.ODD}
    window = 145
    success = "PASS TAIL"

    @classmethod
    def payload(cls):
        shared = super().payload()
        return {name: shared[name] if name in shared else (gfn_t4.DIR/name).read_text()
                for name in cls.files}

    @staticmethod
    def build(compiler, local_gmp):
        command = gfn_t4.build(compiler, local_gmp)
        command[command.index("gfn_product.cu")] = "gfn_tail.cu"
        # The product oracle includes both validators. Link them directly for this trial.
        oracle = command.index("gfn_oracle.cpp")
        command[oracle:oracle+1] = ["quartet_validate.cpp", "quartet_lazy_validate.cpp"]
        return command


if __name__ == "__main__":
    gfn_t4.main(Trial, __doc__)
