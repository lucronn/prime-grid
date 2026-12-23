"""Supervise one short full-width trial of seven versus two GFN checks."""

from pathlib import Path

import gfn_coded_t4
import gfn_t4


class Trial(gfn_coded_t4.Trial):
    name = "gfn-discovery"
    driver = Path(__file__).name
    extra = (*gfn_coded_t4.Trial.extra, driver)
    files = (*gfn_t4.Trial.files, *extra)
    identity = {"calibration": name, "odd": gfn_t4.ODD}
    success = "PASS DISCOVERY"

    @staticmethod
    def build(compiler, local_gmp):
        command = gfn_coded_t4.Trial.build(compiler,local_gmp)
        command.insert(1,"-DGFN_DISCOVERY_TRIAL")
        return command


if __name__ == "__main__":
    gfn_t4.main(Trial, __doc__)
