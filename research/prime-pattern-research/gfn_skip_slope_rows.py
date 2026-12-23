"""Run the staged parity row kernels on a scalar coroutine warp simulator."""

from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_five_sources import _replace
from gfn_pair_connected import COMPILER
from gfn_skip_slope_kernel import ring, stage
from gfn_skip_slope_native import ARMS, fingerprint, sources


def host_rows(source):
    """Keep both actual lane bodies and suspend them at the CUDA collectives."""
    start = source.index("namespace ring {")
    stop = source.index("template<int A>\n__global__ void", start)
    body = source[start:stop].replace("__device__ __forceinline__ ", "")
    for name in ("initialize", "advance"):
        body = _replace(body, "void "+name+"(", "Lane "+name+"(")
    assert body.count("__syncwarp(0xffffffffu);") == 2
    body = body.replace("__syncwarp(0xffffffffu);", "co_await std::suspend_always{};")
    body = _replace(body, "__syncthreads();", "co_await std::suspend_always{};")
    body = _replace(body, "__shfl_sync(", "co_await Shuffle(")
    assert "__sync" not in body and "__shfl" not in body
    return body+"} // namespace ring\n"


def main():
    compiler = ["-std=c++20" if flag == "-std=c++17" else flag for flag in COMPILER]
    source = Path(__file__).with_suffix(".cpp")
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for arm in ARMS:
            if not arm.startswith("row_"):
                continue
            data = sources(arm)
            stage(folder, data)
            (folder/"row_lanes.h").write_text(host_rows(data[ring.HEADER]))
            binary = folder/"check"
            print(arm, fingerprint(data))
            run([*compiler, "-I", folder, source, "-o", binary], check=True, timeout=40)
            run([binary], check=True, timeout=20)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the row checks")
    main()
