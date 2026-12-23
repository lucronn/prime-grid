"""Build one physical tiled transform for the full shifted squaring loop."""

from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import gfn_aligned_octet_tiles as tiles
import gfn_discovery_direct_kernel as kernel
import gfn_discovery_direct_native as native
import gfn_discovery_shift_dense as dense
from gfn_dither_columns_ptx import kernel_bodies
from gfn_five_sources import _replace


LAYOUT = kernel.dispatch.wide.LAYOUT
ROOT = kernel.ROOT


def sources(point):
    """Merge tiled standalone edges and grouped middle with the retimed columns."""
    data = native.sources("shift_"+point)
    original = data[LAYOUT]
    merged = tiles.grouped(tiles.tile_transform(original), tiles.SIGNED)
    split = "template<bool Inverse>\n__global__ void __launch_bounds__(512,2) columns"
    assert merged.split(split)[0] == original.split(split)[0]
    assert merged.count(split) == 1 and merged.count("void column_phase(") == 1
    data[LAYOUT] = merged
    return data


def device_checks(folder, point, data):
    for name, body in data.items():
        (folder/name).write_text(body)
    (folder/"cuda_runtime.h").write_text(kernel.RUNTIME+kernel.WARP+kernel.EXTRA+kernel.SHUFFLE)
    (folder/"cooperative_groups.h").write_text(kernel.STUB)
    counts = {}
    for name, body, ops in kernel_bodies(folder, "#include <square.cu>\n"):
        if "pipeline" in name:
            assert body.count("barrier.sync 1, 512;") == 2
            assert body.count("barrier.sync 2, 512;") == 1
            assert ops["ld.const.b32"] == 1 and ops["st.global.b32"] == 43
            role = "pipeline"+name.split("ILi")[1][0]
        elif "direct_exit" in name:
            role = "exit"+name.split("ILi")[1][0]
        elif "columns" in name:
            role = "inverse" if "ILb1E" in name else "forward"
        else:
            assert "middle" in name
            role = "middle"
        assert role not in counts
        counts[role] = sum(ops.values()), ops["bar.sync"], ops["bar.warp.sync"]
    # The independently compiled standalone exit uses one extra site at high S.
    exit_profile = (495 if point == "low" else 496, 2, 0)
    assert counts == {"pipeline1": (2777, 1, 1), "pipeline3": (2777, 1, 1),
                      "exit1": exit_profile, "exit3": exit_profile,
                      "forward": (1045, 1, 0), "middle": (2340, 2, 2), "inverse": (1041, 1, 0)}, counts
    print("Merged paths, virtual instructions, block and warp barriers", counts)

    # The standalone address checker expects one copy of each load/store.
    code = data[LAYOUT]
    start = code.index("template<bool Before, bool Inverse, bool Held>")
    end = code.index("template<bool Inverse>\n__global__ void __launch_bounds__(512,2) columns")
    field = tiles.grouped(tiles.source(False), tiles.SIGNED, field_major=True)
    # Use the prior tiled exit for the independent stride control. The
    # connected replay below runs the new direct_exit::Layout itself.
    carry = tiles.vector_transfer(tiles.generate("forward"), True, source_count=6)
    tiles.address_test(folder, code[:start]+code[end:], tiles.tile_exit(carry), field)


def host_layout(code):
    # Share the split column arithmetic. The first standalone forward reads
    # field-major input. All other loads and all stores use a 32-word pitch.
    code = _replace(code, "template<bool Before, bool Inverse, bool Held>",
                    "template<bool Before, bool Inverse, bool Held, int InputPitch=32>")
    code = _replace(code, "constexpr int input_pitch = 32;", "constexpr int input_pitch = InputPitch;")
    code = _replace(code, "const int outside = lane%16+(outer/16)*32;",
                    "const int outside = lane%16+(outer/16)*input_pitch;")
    # Expose the same grouped middle offset on the host before the CUDA guard.
    offset = "PAIR_INLINE "+tiles.SIGNED
    guard = "#if defined(__CUDACC__) || defined(__CUDA__)\ntemplate<int From, int To>"
    return _replace(_replace(code, offset, ""), guard, offset+"\n"+guard)


def replay(folder, point, data):
    s = kernel.LOW if point == "low" else kernel.HIGH
    plan = dense.prepare_dense(folder, s)
    assert (folder/kernel.PLAN).read_text() == data[kernel.PLAN]
    (folder/kernel.dispatch.TABLE).write_text(data[kernel.dispatch.TABLE])
    (folder/LAYOUT).write_text(host_layout(data[LAYOUT]))
    (folder/kernel.dispatch.HEADER).write_text(data[kernel.dispatch.HEADER])
    helpers = (ROOT/"gfn_discovery_shift_dense.cpp").read_text().split("int main() {")[0]
    (folder/"dense_reference.hpp").write_text(helpers)
    first = 1 if point == "low" else 3
    binary = folder/"slice"
    run(["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
         "-fsanitize=undefined", "-fno-sanitize-recover=all", "-I", folder, "-I", ROOT,
         "-isystem", "/opt/homebrew/include", "-L/opt/homebrew/lib", f"-DFIRST={first}",
         Path(__file__).with_suffix(".cpp"), "-lgmpxx", "-lgmp", "-o", binary],
        check=True, timeout=45)
    run([binary], input=dense.fixture(plan.radix, (first, 4-first, first)),
        text=True, check=True, timeout=180)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all arithmetic and scheduling checks")
    for endpoint in ("low", "high"):
        print("Endpoint", endpoint)
        packed = sources(endpoint)
        with TemporaryDirectory() as scratch:
            device_checks(Path(scratch), endpoint, packed)
        with TemporaryDirectory() as scratch:
            replay(Path(scratch), endpoint, packed)
