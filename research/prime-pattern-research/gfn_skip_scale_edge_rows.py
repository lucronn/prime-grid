"""Replay the staged upper-half carry lanes with their actual shared edge."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
BARRIER = 'asm volatile("barrier.sync 2, 512;" ::: "memory");'
COMPILER = ["clang++", "-std=c++20", "-O2", "-Wall", "-Wextra", "-Werror",
            "-fsanitize=undefined", "-fno-sanitize-recover=all"]


def lanes(folder):
    """Only replace CUDA annotations and synchronization instructions."""
    ring = (folder/"gfn_ring_kernel.cuh").read_text()
    transform = (folder/"gfn_pair_transform.cuh").read_text()
    assert ring.count(BARRIER) == ring.count("barrier.sync") == 1
    assert transform.count("barrier.sync 1, 512;") == 2
    assert transform.count("barrier.sync 3, 256;") == 2
    assert transform.count("barrier.sync") == 4
    for statement in (
        "const bool upper = physical >= threads;",
        "const bool carry = upper && id < carry_blocks;",
        "if (epoch) grid.sync();",
        "CarryStorage& state = storage[1].carry;",
        "initialize<A>(work,draws,state,id*warps,parity);",
        "advance<A>(work,scratch+(t%slots)*fields*plane,draws,state,id*warps,t,parity,next);",
    ):
        assert ring.count(statement) == 1
    body = ring[ring.index("namespace ring {"):ring.index("struct Ports {")]
    assert body.count("const int lane = threadIdx.x%threads;") == 2
    assert body.count("__syncwarp(0xffffffffu);") == 2 and body.count("__shfl_sync(") == 1
    body = body.replace("__device__ __forceinline__ ", "")
    for function in ("initialize", "advance"):
        assert body.count(f"void {function}(") == 1
        body = body.replace(f"void {function}(", f"Lane {function}(")
    body = body.replace(BARRIER, "co_await named_barrier();")
    body = body.replace("__syncwarp(0xffffffffu);", "co_await std::suspend_always{};")
    body = body.replace("__shfl_sync(", "co_await Shuffle(")
    assert "__sync" not in body and "asm " not in body and "__shfl" not in body
    return body+"} // namespace ring\n"


def check(folder, scaled):
    # Use the existing coroutine frame and shuffle implementation.
    support = (ROOT/"gfn_skip_slope_rows.cpp").read_text().split("#include <row_lanes.h>")[0]
    assert support.count("struct { int x; } threadIdx;") == 1
    support = support.replace("struct { int x; } threadIdx;", "struct { uint32_t x; } threadIdx;")
    source = ROOT/"gfn_skip_scale_edge_rows.cpp"
    names = sorted([*folder.glob("gfn_*.cuh"), *folder.glob("gfn_*.h"), folder/"square.cu"])
    manifest = "".join(f"{p.name} {sha256(p.read_bytes()).hexdigest()}\n" for p in names)
    print(folder.name, sha256(manifest.encode()).hexdigest(), flush=True)
    with TemporaryDirectory() as tmp:
        path = Path(tmp)
        (path/"warp.h").write_text(support)
        (path/"row_lanes.h").write_text(lanes(folder))
        binary = path/"edge"
        run([*COMPILER, "-I", path, "-I", folder, f"-DSCALED={int(scaled)}",
             source, "-o", binary], check=True, timeout=45)
        run([binary], check=True, timeout=60)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable source checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("staged", type=Path, help="parent of packed_one, control_one etc.")
    parser.add_argument("--arm", choices=("packed", "control"))
    parser.add_argument("--point", choices=("one", "four"))
    args = parser.parse_args()
    for arm in ([args.arm] if args.arm else ("packed", "control")):
        for point in ([args.point] if args.point else ("one", "four")):
            check(args.staged/f"{arm}_{point}", arm == "packed")
