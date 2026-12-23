"""Replay the generated scaled T4 seed, refresh, ordinary square and signed exit on CPU."""

from argparse import ArgumentParser
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_five_sources import _replace
from gfn_grid_t4 import CASES
from gfn_skip_held_t4 import configuration
import gfn_skip_scale_native as native


def stage(folder, data):
    for name in ("gfn_skip_carry.cuh", "gfn_skip_plan.h", "gfn_skip_oriented.cuh",
                 "gfn_skip_transform.cuh", "gfn_dither_ntt.h", "gfn_skip_refresh.cuh",
                 "gfn_skip_refresh_plan.h", "gfn_skip_export.cuh", "gfn_skip_export_plan.h",
                 "quartet_radix.h", "quartet_lazy_validate.cpp"):
        (folder/name).write_text(data[name])
    vector = data["gfn_pair_trial.cu"].split("struct Vector {")[1]
    seed = vector[vector.index("    void seed()"):vector.index("    void step(")]
    seed = _replace(seed, "void seed()", "void seed(U* input, uint8_t* parity)")
    (folder/"seed.h").write_text(seed)
    quantize, = (line for line in data["gfn_pair_common.cuh"].splitlines()
                 if "for (auto& u : tables.host)" in line)
    (folder/"quantize.h").write_text(_replace(quantize, "tables.host", "draws")+"\n")

    # Adapt the existing scalar traversal to the namespaced paired worker.
    transform = native.terminal.host(True, row=True)
    transform = transform.replace("pair_transform", "skip_transform").replace("oriented", "skip_oriented")
    (folder/"transform.cpp").write_text(transform)
    simulator = Path(native.simulator.__file__).with_suffix(".cpp").read_text()
    includes = simulator[:simulator.index("namespace pair_transform")]
    lanes = simulator[simulator.index("struct Lane {"):simulator.index("struct Shuffle ")]
    carry = native.host_exit(data["gfn_skip_carry.cuh"])
    (folder/"exit_lanes.h").write_text((includes+lanes+carry).replace("dither_carry", "skip_carry"))


def check(point, single):
    shift, d, _ = CASES[point]
    data = configuration(point).payload()
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        stage(folder, data)
        binary = folder/"seed"
        compiler = list(native.COMPILER)
        compiler[1] = "-std=c++20"
        run([*compiler, "-I", folder, "-isystem", "/opt/homebrew/include", "-DDITHER_COMBINED",
             f"-DGFN_BASE_SHIFT={shift}", f"-DQUARTET_ODD={d}ULL", f"-DPACKED_D={d}ULL",
             folder/"transform.cpp", folder/"quartet_lazy_validate.cpp", Path(__file__).with_suffix(".cpp"),
             "-L/opt/homebrew/lib", "-lgmpxx", "-lgmp", "-o", binary], check=True, timeout=45)
        run([binary, *(["--single"] if single else [])], check=True, timeout=45)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable generated worker checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--point", choices=CASES)
    cli.add_argument("--single", action="store_true", help="stop after the first step to 27S")
    args = cli.parse_args()
    for point in ([args.point] if args.point else CASES):
        check(point, args.single)
