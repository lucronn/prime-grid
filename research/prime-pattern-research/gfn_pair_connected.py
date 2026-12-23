"""Cross-check full oriented squares, protected export and virtual device work."""

from argparse import ArgumentParser
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import gfn_pair_boundary as boundary
import gfn_pair_kernel as carry
from gfn_dither_columns_ptx import CARRY, ROOT, RUNTIME, kernels
from gfn_dither_device import header
from gfn_packed_schedule import AXES

TRANSFORM = ROOT/"gfn_pair_transform_test.cpp"
CONNECTED = ROOT/"gfn_pair_connected_test.cpp"
COMPILER = ["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
            "-fsanitize=undefined", "-fno-sanitize-recover=all"]
ARITHMETIC = """
#include <gfn_pair_transform.cuh>
#include <gfn_dither_transform.cuh>
#include <gfn_dither_export.cuh>
"""+CARRY
EXTRA = """
#define __constant__ __attribute__((constant))
__device__ __forceinline__ unsigned atomicOr(unsigned* ptr, unsigned value) {
    return __atomic_fetch_or(ptr,value,__ATOMIC_RELAXED);
}
"""


def sources(d):
    result = boundary.sources(d)
    result[carry.KERNEL] = carry.signed_source((ROOT/carry.KERNEL).read_text(), False)
    result[carry.PLAN] = carry.specialization(d, 1)+carry.specialization(d, 3)
    return result


def stage(folder, d):
    for name, content in sources(d).items():
        (folder/name).write_text(content)


def check_transform(folder):
    binary = folder/"square"
    run([*COMPILER, TRANSFORM, "-o", binary], check=True, timeout=40)
    run([binary], check=True, timeout=60)


def connect(folder):
    # Compile the full-width layout once. Only the carry and export depend on D.
    layout = folder/"layout.o"
    run([*COMPILER, "-DDITHER_COMBINED", "-c", TRANSFORM, "-o", layout],
        check=True, timeout=35)
    for d in AXES:
        stage(folder, d)
        binary = folder/"connected"
        run([*COMPILER, f"-DPACKED_D={d}u", "-I", folder, "-I", ROOT,
             "-isystem", "/opt/homebrew/include", "-L/opt/homebrew/lib",
             CONNECTED, layout, "-lgmpxx", "-lgmp", "-o", binary], check=True, timeout=40)
        run([binary], check=True, timeout=60)


def totals(entries):
    baseline = signed = 0
    baseline_count = signed_count = 0
    boundaries = {}
    carries = {}
    for name, ops in entries:
        count = sum(ops.values())
        if "dither_carry" in name:
            assert ops["bar.sync"] == 2
            multiplier = next(a for a in (1, 3) if f"Li{a}E" in name)
            carries[multiplier] = count
        elif "transform" in name:
            assert ops["bar.sync"] == (8 if "middle" in name else 4)
            if "pair_transform" in name:
                signed_count += 1
                signed += count*11
            else:
                baseline_count += 1
                baseline += count*(2 if "ILb1E" in name else 9)
        else:
            label = next(kind for kind in ("refresh", "convert", "validate") if kind in name)
            boundaries[label] = count
    assert (baseline_count, signed_count, len(boundaries), len(carries)) == (6, 3, 3, 2)
    return baseline*(1 << 17), signed*(1 << 17), carries, boundaries


def compare(folder):
    threads = ((2**21+253)//254)*256
    for aligned in (False, True):
        runtime = RUNTIME+EXTRA
        if aligned:
            runtime = runtime.replace("struct uint2", "struct alignas(8) uint2")
        (folder/"cuda_runtime.h").write_text(runtime)
        for d in AXES:
            (folder/carry.KERNEL).write_text((ROOT/carry.KERNEL).read_text())
            (folder/carry.PLAN).write_text(header(d))
            old = carry.count(folder,d)
            stage(folder,d)
            base, signed, current, boundaries = totals(kernels(folder, ARITHMETIC, f"-DPACKED_D={d}u"))
            print("Aligned reference, D, transform totals, boundary kernels",
                  aligned, d, base, signed, boundaries)
            for a in (1, 3):
                before = base+threads*old[a]
                after = signed+threads*current[a]
                print("Multiplier, original, revised, reduction %", a, before, after, 100*(1-after/before))
                assert after < before


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all full-width checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--only", choices=("transform", "connected", "compiler"))
    args = parser.parse_args()
    with TemporaryDirectory() as tmp:
        directory = Path(tmp)
        if args.only in (None, "transform"):
            check_transform(directory)
        if args.only in (None, "connected"):
            connect(directory)
        if args.only in (None, "compiler"):
            compare(directory)
