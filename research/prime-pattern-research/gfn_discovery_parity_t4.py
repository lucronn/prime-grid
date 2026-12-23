"""Preflight or supervise a single free T4 measurement of the joined parity grid."""

from hashlib import sha256
import json
from pathlib import Path
import sys

import gfn_t4


DRIVER = Path(__file__).name
UNIT = "gfn_discovery_parity_trial.cu"
SEGMENT = "gfn_discovery_parity_segment.cuh"
ORACLE = "gfn_discovery_parity_oracle.h"
SENSOR = "gfn_warp_sensor.cuh"


class Trial(gfn_t4.Trial):
    name = "gfn-discovery-parity-484"
    identity = {"calibration": name}
    driver = DRIVER
    window = 180
    success = "PASS PARITY CHAIN"
    needs_gmp = False
    files = (DRIVER, gfn_t4.DRIVER, UNIT, SEGMENT, ORACLE, SENSOR,
             "parity_constants.hpp", "parity_schedule.h", "gfn_discovery_direct_plan.h",
             "gfn_discovery_direct_carry.cuh", "gfn_discovery_direct_ring.cuh",
             "gfn_discovery_direct_exit.cuh", "gfn_aligned_octet_dispatch.cuh",
             "gfn_aligned_octet_dispatch.inc", "gfn_ring_kernel.cuh", "gfn_pair_transform.cuh",
             "gfn_oriented.cuh", "gfn_dither_ntt.h")

    @staticmethod
    def payload():
        from gfn_discovery_parity_dense import constants
        from gfn_discovery_parity_kernel import plan, sources
        from gfn_discovery_parity_launch import segment
        from gfn_discovery_parity_schedule import schedule

        data = sources()
        del data["square.cu"]
        for name in (DRIVER, gfn_t4.DRIVER, UNIT, ORACLE, SENSOR):
            data[name] = (gfn_t4.DIR/name).read_text()
        p = plan()
        data[SEGMENT] = segment()
        data["parity_constants.hpp"] = constants(p)
        data["parity_schedule.h"] = schedule(p)
        return data

    @staticmethod
    def build(compiler, local_gmp):
        gfn_t4.require(compiler in gfn_t4.COMPILERS and not local_gmp, "unexpected toolchain")
        return ["nvcc", "-ccbin", compiler, "-std=c++17", "-O3", "-I.", "-arch=sm_75",
                "-Xptxas=-v", "-o", "check", UNIT, "-ldl"]


def preflight():
    from subprocess import run
    from tempfile import TemporaryDirectory
    from gfn_discovery_shift_launch import CLANG, EXTRA, HOST, RUNTIME, SHUFFLE, STUB, WARP
    from gfn_dither_columns_ptx import kernel_bodies

    data, _ = gfn_t4.package(gfn_t4.supervisor(Trial))
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name, body in data.items():
            (folder/name).write_text(body)
        (folder/"cuda_runtime.h").write_text(RUNTIME+WARP+EXTRA+SHUFFLE+HOST)
        (folder/"cooperative_groups.h").write_text(STUB)
        run([CLANG, "-std=c++17", "-I.", "-x", "cuda", "--cuda-gpu-arch=sm_75",
             "-nocudainc", "-nocudalib", "-fsyntax-only", UNIT], cwd=folder, check=True, timeout=30)
        bodies = list(kernel_bodies(folder, f"#include <{UNIT}>\n"))
        assert len(bodies) == 8
        for a in (1, 3):
            symbol = f"_ZN4ring8pipelineILi{a}EEE"
            body, ops = next((body, ops) for name, body, ops in bodies if name.startswith(symbol))
            assert ops["ld.global.b8"] == 4 and ops["st.global.b8"] == 1
            assert ops["ld.const.b32"] == ops["bar.sync"] == ops["bar.warp.sync"] == 1
            assert body.count("barrier.sync 1, 512;") == 2 and body.count("barrier.sync 2, 512;") == 1
            print("Pipeline", a, "PTX", sum(ops.values()))
        hashes = gfn_t4.sources(folder, Trial.files)
        print("Source manifest", sha256(json.dumps(hashes, sort_keys=True).encode()).hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable validation")
    args = sys.argv[1:]
    if not args:
        preflight()
    elif args == ["--run"]:
        from gfn_inverse_t4 import run_free

        run_free(Trial)
    else:
        gfn_t4.require(not any("--run".startswith(arg) for arg in args if arg.startswith("--")),
                       "use --run alone for a single supervised free trial")
        gfn_t4.main(Trial, __doc__)
