"""Time complete chains of generalized Fermat squares on one supervised free T4."""

from pathlib import Path
import sys

import gfn_ring_t4 as probe
import gfn_t4


class Trial(probe.Trial):
    name = "gfn-ring-chain-four"
    driver = Path(__file__).name
    files = (*probe.Trial.files, driver, "gfn_ring_chain.cuh", "gfn_warp_sensor.cuh",
             "gfn_pair_refresh.cuh", "gfn_pair_refresh_plan.h", "ring_schedule.h")
    identity = {"calibration": name}
    success = "PASS RING CHAIN"
    window = 180

    @classmethod
    def payload(cls):
        import gfn_grid_t4 as grid
        import gfn_pair_boundary as boundary
        from gfn_five_sources import _replace

        data = probe.Trial.payload()
        for name in (cls.driver, "gfn_ring_chain.cuh", "gfn_warp_sensor.cuh"):
            data[name] = (gfn_t4.DIR/name).read_text()
        shift, odd, _ = grid.CASES["four"]
        gfn_t4.require((shift, odd) == (4, 55_826_137_939), "wrong ring base")
        schedule = {}
        grid.schedule(schedule, "four")
        gfn_t4.require("0x1384FA3Eu" in schedule["quartet_schedule.h"], "wrong prefix")
        data["ring_schedule.h"] = schedule["gfn_export_schedule.h"]
        boundary.bounds()
        data["gfn_pair_refresh.cuh"] = boundary.refresh_source().replace(
            "dither_refresh", "pair_refresh").replace("gfn_refresh_plan.h", "gfn_pair_refresh_plan.h")
        data["gfn_pair_refresh_plan.h"] = boundary.refresh_plan(odd, shift=shift)

        unit = "gfn_ring_probe.cu"
        source = _replace(data[unit], "namespace {", f"""#include <dlfcn.h>
#include "ring_schedule.h"
constexpr uint64_t PACKED_D = {odd}ULL;
#include "gfn_pair_refresh.cuh"

namespace {{""")
        source = _replace(source, "} // namespace", """#include "gfn_warp_sensor.cuh"
#include "gfn_ring_chain.cuh"
} // namespace""")
        data[unit] = _replace(source, '    std::puts("PASS RING PROBE");', f"""
    require(one && three,"both cooperative kernels must fit");
    chain();
    std::puts("{cls.success}");""")
        return data

    @staticmethod
    def build(compiler, local_gmp):
        return [*probe.Trial.build(compiler, local_gmp), "-ldl"]


if __name__ == "__main__":
    args = sys.argv[1:]
    if args == ["--run"]:
        from gfn_inverse_t4 import run_free

        run_free(Trial)
    else:
        gfn_t4.require(not any("--run".startswith(arg) for arg in args if arg.startswith("--")),
                       "use --run alone for a supervised free trial")
        gfn_t4.main(Trial, __doc__)
