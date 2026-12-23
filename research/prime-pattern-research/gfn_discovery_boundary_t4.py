"""Preflight, run or audit one supervised free T4 parity boundary measurement."""

from argparse import ArgumentParser
from pathlib import Path
import sys

import gfn_t4


DRIVER = Path(__file__).name
UNIT = "gfn_discovery_boundary_trial.cu"
TABLES = "gfn_discovery_boundary_tables.h"


class Trial(gfn_t4.Trial):
    name = "gfn-discovery-parity-boundary"
    identity = {"calibration": name}
    driver = DRIVER
    window = 180
    success = "PASS PARITY BOUNDARY"
    files = (DRIVER, gfn_t4.DRIVER, UNIT, "gfn_discovery_boundary.cuh",
             "gfn_discovery_boundary_reference.h", "gfn_warp_sensor.cuh", TABLES)

    @staticmethod
    def payload():
        from gfn_discovery_boundary import tables

        data = {name: (gfn_t4.DIR / name).read_text() for name in Trial.files if name != TABLES}
        data[TABLES] = tables()
        return data

    @staticmethod
    def build(compiler, local_gmp):
        command = gfn_t4.build(compiler, local_gmp)
        start = command.index("gfn_product.cu")
        command[start:start+2] = ["-Xptxas=-v", UNIT, "-ldl"]
        command.remove(f"-DQUARTET_ODD={gfn_t4.ODD}")
        return command


def preflight(data):
    from subprocess import run
    from tempfile import TemporaryDirectory
    from gfn_discovery_match_preflight import DECLARATIONS
    from gfn_discovery_shift_launch import CLANG, EXTRA, HOST, RUNTIME, SHUFFLE, WARP
    from gfn_dither_columns_ptx import kernel_bodies

    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name, body in data.items():
            (folder / name).write_text(body)
        worker = (f"from {Path(DRIVER).stem} import Trial\n"
                  f"assert Trial.files == {Trial.files!r}\n"
                  f"assert Trial.build('g++-13', True) == {Trial.build('g++-13', True)!r}\n")
        run([sys.executable, "-B", "-E", "-S", "-c", worker], cwd=folder, check=True, timeout=10)
        (folder / "cuda_runtime.h").write_text(RUNTIME+WARP+EXTRA+SHUFFLE+HOST+DECLARATIONS)
        (folder / "sys").mkdir()
        (folder / "sys/random.h").write_text("#pragma once\n")
        flags = ["-isystem", "/opt/homebrew/include"]
        run([CLANG, "-std=c++17", "-I.", "-x", "cuda", "--cuda-gpu-arch=sm_75",
             "-nocudainc", "-nocudalib", "-fsyntax-only", *flags, UNIT],
            cwd=folder, check=True, timeout=30)
        kernels = list(kernel_bodies(folder, f"#include <{UNIT}>\n", *flags))
        assert len(kernels) == 5
        for name, _, ops in kernels:
            print("Device entry and PTX instructions", name, sum(ops.values()))


def main():
    if not __debug__:
        raise RuntimeError("enable all checks")
    if "--remote" in sys.argv:
        return gfn_t4.main(Trial, __doc__)
    cli = ArgumentParser(description=__doc__, allow_abbrev=False)
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument("--run", action="store_true")
    mode.add_argument("--status", action="store_true")
    mode.add_argument("--verify", metavar="ATTEMPT")
    args = cli.parse_args()
    if args.status:
        return gfn_t4.main(Trial, __doc__)
    if args.verify:
        from gfn_discovery_boundary_receipt import verify
        return verify(args.verify)

    from gfn_discovery_match_t4 import manifest
    data, _ = gfn_t4.package(gfn_t4.supervisor(Trial))
    digest = manifest(data)
    print("Source manifest", len(data), digest)
    if args.run:
        from gfn_discovery_boundary_receipt import MANIFEST, verify
        from gfn_inverse_t4 import run_free

        gfn_t4.require(digest == MANIFEST, "unregistered trial sources")
        Trial.payload = staticmethod(lambda: data)
        report = run_free(Trial)
        return verify(report["attempt"])
    preflight(data)


if __name__ == "__main__":
    main()
