"""Replay the emitted 76-block grid against a full-pitch, GMP-checked square."""

from argparse import ArgumentParser
from pathlib import Path
import re
from subprocess import run
from tempfile import TemporaryDirectory

import gfn_skip_both as moved
from gfn_five_sources import _replace
from gfn_skip_both import front
from gfn_skip_scale_edge_columns import section


def column_lanes(layout):
    pairs = re.findall(r"y\.(r\d+) = __shfl_xor_sync\(0xffffffffu,x\.(r\d+),16\);", layout)
    assert len(pairs) == 16 and pairs == re.findall(r"y\.(r\d+) = partner\.(r\d+);", layout)
    slots = section(layout, "template<int Stride>\nPAIR_INLINE int column_slot",
                    "template<bool Inverse>\n__global__")
    body = section(layout, "template<bool Inverse, bool Held>\nPAIR_INLINE void ring_columns",
                   "__global__ void __launch_bounds__(256,3) middle")
    body = _replace(body, "PAIR_INLINE void ring_columns(", "Lane column_lane_body(")
    body = _replace(body, "* scratch) {", "* scratch, ColumnWords* send) {")
    assert body.count("__syncthreads();") == 2
    body = body.replace("__syncthreads();", "co_await std::suspend_always{};")
    for inverse, src, dst in (("false", "x", "y"), ("true", "y", "x")):
        body = _replace(body, f"{dst} = exchange<{inverse}>({src},lane);",
                        f"""send[lane] = {src};
        co_await std::suspend_always{{}};
        {dst} = exchange<{inverse}>({src},lane,send[lane^16]);""")
    return ("namespace pair_transform::detail {\n"+slots.replace("PAIR_INLINE", "inline")
            +body+"} // namespace pair_transform::detail\n")


def blocks(ring):
    """Keep all dispatch, pointer, index and alias decisions in the generated loop."""
    body = ring[ring.index("template<int A>\n__global__ void"):]
    body = _replace(body, "__global__ void __launch_bounds__(threads,2) pipeline(",
                    "Lane pipeline(int id,")
    body = _replace(body, """    __shared__ Storage a;
    const auto grid = cooperative_groups::this_grid();
    const int id = blockIdx.x;
    S edge_correction = 0;""", """    Storage a{};
    if (id >= 2*column_blocks) std::construct_at(&a.carry);
    Edges edge_correction{};""")
    body = _replace(body, "if (epoch) grid.sync();",
                    "if (epoch) co_await std::suspend_always{};")
    body = _replace(body, "initialize<A>(", "start_block<A>(")
    body = _replace(body, "edge_correction = a.carry.edge[threadIdx.x/width];",
                    "for (int i=0; i<threads; ++i) edge_correction[i] = a.carry.edge[i/width];")
    return "namespace ring {\n"+_replace(body, "advance<A>(", "advance_block<A>(")


def check(folder, arm, point, *, data=None):
    if data is None:
        data = moved.sources(arm, point)
    front.stage_rows(folder, data)
    (folder/"columns.h").write_text(column_lanes(data[front.LAYOUT]))
    (folder/"blocks.h").write_text(blocks(data[front.RING]))
    run_reference(folder, arm, point, data, Path(__file__).with_suffix(".cpp"))


def run_reference(folder, arm, point, data, source):
    """Compare a staged cooperative harness to the same full-pitch GMP oracle."""
    host = front.late.host if arm == "middle" else front.base.terminal.host
    reference = host(True, row=True).split("#ifdef DITHER_COMBINED", 1)[0]
    # Start the comparison immediately after the middle pass. Only the
    # reference runs the independent full-pitch inverse and forward columns.
    reference = _replace(reference, "    columns<true>(data,w);", "")
    reference = _replace(reference, "namespace {", "namespace reference {")
    (folder/"reference.h").write_text(reference)
    compiler = list(front.base.COMPILER)
    compiler[1] = "-std=c++20"
    binary = folder/"join"
    print(arm, point, moved.fingerprint(data), flush=True)
    run([*compiler, "-I", folder, "-I", front.ROOT, "-isystem", "/opt/homebrew/include", "-L/opt/homebrew/lib",
         f"-DGFN_BASE_SHIFT={moved.POINTS[point]}", source,
         "-lgmpxx", "-lgmp", "-o", binary], check=True, timeout=45)
    run([binary], check=True, timeout=90)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable generated code checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--arm", choices=("both", "middle"))
    cli.add_argument("--point", choices=moved.POINTS)
    args = cli.parse_args()
    for arm in ([args.arm] if args.arm else ("both", "middle")):
        for point in ([args.point] if args.point else moved.POINTS):
            with TemporaryDirectory() as tmp:
                check(Path(tmp), arm, point)
