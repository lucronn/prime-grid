"""Count static PTX sites in the fourth-power joins with the offline Clang frontend.

The counts include both sides of branches and each loop body once as emitted.
Register allocation, spills, occupancy and issued instructions require a device
toolchain or measurements. A local array here is an explicit PTX allocation.
"""

from collections import Counter
from pathlib import Path
import re
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_dither_columns_ptx import ROOT, RUNTIME


# Keep the real launch constraints and lower atomics to instructions. The
# declarations used for syntax-only preflight would leave external calls.
BOUNDS = r"""
#undef __launch_bounds__
#define __launch_bounds__(...) __attribute__((launch_bounds(__VA_ARGS__)))
"""
BUILTINS = RUNTIME + BOUNDS + r"""
__device__ __forceinline__ int __clzll(unsigned long long x) {
    return x ? __builtin_clzll(x) : 64;
}
__device__ __forceinline__ unsigned atomicExch(unsigned* p, unsigned x) {
    return __atomic_exchange_n(p, x, __ATOMIC_RELAXED);
}
__device__ __forceinline__ unsigned atomicOr(unsigned* p, unsigned x) {
    return __atomic_fetch_or(p, x, __ATOMIC_RELAXED);
}
__device__ __forceinline__ unsigned long long atomicAdd(
        unsigned long long* p, unsigned long long x) {
    return __atomic_fetch_add(p, x, __ATOMIC_RELAXED);
}
"""


def assembly(folder, filename, *, runtime=None):
    """Keep module declarations and launch bounds alongside each entry body."""
    with TemporaryDirectory() as include:
        if runtime is None:
            runtime = Path(include)/"cuda_runtime.h"
            runtime.write_text(BUILTINS)
        cmd = ["/opt/homebrew/opt/llvm@22/bin/clang++", "-std=c++17", "-O3",
               "-I", include, "-I.", "-I", ROOT, "-include", runtime,
               "-x", "cuda", "--cuda-gpu-arch=sm_75", "-nocudainc", "-nocudalib",
               "-Xclang", "-target-feature", "-Xclang", "+ptx75",
               "--cuda-device-only", "-S", filename, "-o", "-"]
        result = run(cmd, cwd=folder, check=True, stdout=-1, text=True, timeout=30)
    if ".target sm_75" not in result.stdout or ".version 7.5" not in result.stdout:
        raise ValueError("unexpected PTX target")
    return result.stdout


def audit(folder, filename):
    """Compile a .cu file from folder and return a record per instantiated kernel."""
    ptx = assembly(folder, filename)
    # Template instantiations can declare all their shared arrays at module
    # scope. Charge each kernel only for its own referenced workspace.
    shared = re.findall(r"\.shared\s+\.align\s+\d+\s+\.b8\s+([\w$]+)\[(\d+)\];", ptx)
    records = {}
    for entry in ptx.split(".visible .entry ")[1:]:
        header, code = entry.split("{", 1)
        name = header.split("(", 1)[0]
        body = code.split("\n}", 1)[0]
        if name in records:
            raise ValueError(f"duplicate PTX entry {name}")
        call = re.search(r"\bcall(?:\.uni)?\s+[^;]+", body)
        if call:
            raise ValueError(f"out-of-line call in {name}: {call[0]}")
        symbols = set(re.findall(r"[\w$]+", body))
        workspaces = [int(size) for symbol, size in shared if symbol in symbols]
        if len(workspaces) != 1:
            raise ValueError(f"expected one static shared workspace in {name}, got {workspaces}")
        local = re.findall(r"\.local\s+\.align\s+\d+\s+\.b8\s+[\w$]+\[(\d+)\];", body)
        if ".local" in body and not local:
            raise ValueError(f"unrecognized PTX local memory in {name}")
        bounds = re.search(r"\.maxntid\s+(\d+)\s+\.minnctapersm\s+(\d+)", header)
        if not bounds:
            raise ValueError(f"missing launch bounds in {name}")
        threads, blocks = map(int, bounds.groups())
        ops = Counter(re.findall(r"^\s*(?:@!?%p\d+\s+)?([a-z][\w.]+)\b", body, re.M))
        products = sum(n for op, n in ops.items() if re.fullmatch(r"(?:mul|madc?)\..*\.[su]\d+", op))

        def count(prefix):
            return sum(n for op, n in ops.items() if op.startswith(prefix))

        record = dict(total=ops.total(), shared=workspaces[0], local=sum(map(int, local)),
                      max_threads=threads, min_blocks=blocks, barriers=ops["bar.sync"],
                      warps=ops["bar.warp.sync"], shuffles=count("shfl."), atomic=count(("atom.", "red.")),
                      loads=count(("ld.shared.", "ld.global.")), stores=count(("st.shared.", "st.global.")),
                      integer_products=products)
        print("Static sm_75 PTX", name, record)
        records[name] = dict(record, ops=ops)
    if not records:
        raise ValueError(f"no visible PTX entries in {filename}")
    return records
