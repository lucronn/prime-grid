"""Recheck the two GFN square variants at the low end of the radix interval."""

from pathlib import Path

import gfn_tail_t4
import gfn_t4


ODD = 77_137_957


class Trial(gfn_tail_t4.Trial):
    name = "gfn-tail-repeat"
    driver = Path(__file__).name
    files = (*gfn_tail_t4.Trial.files, driver)
    identity = {"calibration": name, "odd": ODD}

    @classmethod
    def payload(cls):
        from gfn_prepare import schedule

        data = super().payload()
        data[gfn_t4.SCHEDULE] = schedule(ODD)
        return data

    @staticmethod
    def build(compiler, local_gmp):
        command = gfn_tail_t4.Trial.build(compiler, local_gmp)
        i = command.index(f"-DQUARTET_ODD={gfn_t4.ODD}")
        command[i:i+1] = [f"-DQUARTET_ODD={ODD}", "-DREVERSE_BLOCK_ORDERS"]
        return command


if __name__ == "__main__":
    gfn_t4.main(Trial, __doc__)
