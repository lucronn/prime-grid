"""Run the generated signal dispatch with suspended blocks and full signed GMP checks."""

from argparse import ArgumentParser
from pathlib import Path
import re
from tempfile import TemporaryDirectory

import gfn_skip_both_join as joined
import gfn_skip_signal as signal
from gfn_five_sources import _replace
from gfn_skip_signal import front, moved


SUSPEND = "co_await std::suspend_always{};"


def host_columns(layout, relay=False):
    """Keep the actual acquire and release predicates at the two transpose cuts."""
    hook = Path(__file__).with_suffix(".cpp").read_text()
    layout = _replace(layout, signal.HELPERS, "")
    if relay:
        start = hook.index("template<bool Inverse, bool Held>")
        end = hook.index("} // namespace pair_transform::detail", start)
        return joined.column_lanes(layout)+hook[:start]+hook[end:]
    acquire = _replace(signal.ACQUIRE, "while (observe(flag) < U(tile-1)) {}",
                       "while (!ready<1,1>(flag,U(tile-1))) "+SUSPEND)
    hook = _replace(hook, "HOST_ACQUIRE", acquire.strip())
    hook = _replace(hook, "HOST_RELEASE", signal.RELEASE.strip())
    layout = _replace(layout, signal.ACQUIRE, "")
    layout = _replace(layout, signal.RELEASE, "")
    if "TileWord* scratch, U* flag, int tile)" in layout:
        hook = _replace(hook, "S* scratch, U* flag", "TileWord* scratch, U* flag")
    if "const Bank* table, U narrow," in layout:
        from gfn_skip_column_offsets import host_hook
        hook = host_hook(hook, wide="U narrow, U wide," in layout)
    layout = _replace(layout, "* scratch, U* flag, int tile) {", "* scratch) {")
    return joined.column_lanes(layout)+hook


def host_blocks(source, relay=False):
    """Collapse blocks into coroutines, retaining all pointer and flag calculations."""
    body = source[source.index(signal.PIPELINE):]
    body = _replace(body, "__global__ void __launch_bounds__(threads,2) pipeline(",
                    "Lane pipeline(int id,")
    body = _replace(body, """    __shared__ Storage a;
    const int id = blockIdx.x;
    const int lane = threadIdx.x;""", """    Storage a{};
    if (id >= 2*column_blocks) std::construct_at(&a.carry);
    const int lane = 0;""")
    body = _replace(body, "if (id == 0 && lane < 96) inverse[lane] = 0;",
                    "if (id == 0) for (int j=0; j<threads; ++j) if (j < 96) inverse[j] = 0;")
    body = _replace(body, "cooperative_groups::this_grid().sync();", SUSPEND)
    body = _replace(body, "if (lane >= 32 && lane < 64) ", "")
    body = _replace(body, "__syncwarp(0xffffffffu);", "")
    body = _replace(body, "initialize<A>(", "start_block<A>(")
    body = _replace(body, "S edge_correction = a.carry.edge[lane/width];",
                    "Edges edge_correction{};\n        for (int i=0; i<threads; ++i) "
                    "edge_correction[i] = a.carry.edge[i/width];")
    body = _replace(body, "advance<A>(", "advance_block<A>(")
    assert body.count("__syncthreads();") == 5
    body = body.replace("__syncthreads();", SUSPEND)
    body, n = re.subn(r"pair_transform::detail::await_group(<[^;]+);",
                      r"while (!pair_transform::detail::ready\1) "+SUSPEND, body)
    assert n == 5
    if relay:
        # Stall the owner of the first high half. It must not issue a later
        # generation until the scheduler releases it.
        start = "const int t = 2*i-bank;"
        body = _replace(body, start, start+"\n            while (i == 0 && id == column_blocks+1 "
                        "&& pair_transform::detail::trace.hold) "+SUSPEND)
        assert body.count("pair_transform::detail::ring_columns<") == 2
        return "namespace ring {\n"+body

    def task(match):
        call = match[0].replace("ring_columns", "column_task")
        return ("{\n                auto column = "+call+"\n"
                "                while (!column.frame.done()) {\n"
                "                    "+SUSPEND+"\n"
                "                    column.frame.resume();\n"
                "                }\n"
                "                column.frame.destroy();\n            }")

    body, n = re.subn(r"pair_transform::detail::ring_columns<[^;]+;", task, body)
    assert n == 3
    return "namespace ring {\n"+body


def check(folder, arm, point, *, relay=False, data=None, paired_reference=False, harness=None):
    if data is None and relay:
        from gfn_skip_relay import sources
        data = sources(arm, point)
    if data is None:
        data = signal.sources(arm, point)
    harness = stage_grid(folder, data, relay=relay, paired_reference=paired_reference, harness=harness)
    path = folder/"check.cpp"
    path.write_text(harness)
    joined.run_reference(folder, arm, point, data, path)


def stage_grid(folder, data, *, relay=False, paired_reference=False, harness=None):
    """Stage the generated grid and return its full-pitch comparison harness."""
    front.stage_rows(folder, data)
    (folder/"columns.h").write_text(host_columns(data[front.LAYOUT], relay))
    (folder/"blocks.h").write_text(host_blocks(data[front.RING], relay))
    if harness is None:
        harness = Path(joined.__file__).with_suffix(".cpp").read_text()
    if paired_reference:
        # Direct dots in the candidate, shared input pairs in the full-pitch oracle.
        for operation in ("lift_at", "correction", "emit_at"):
            harness = _replace(harness, f"dc::{operation}<false,A>", f"dc::{operation}<true,A>")
    if not relay:
        start = harness.index("namespace pair_transform::detail {")
        harness = harness[:start]+harness[harness.index("namespace ring {", start):]
    start = harness.index("    // Initialization runs epoch zero.")
    mode = "true" if relay else "false"
    drive = f"    drive<A,{mode}>(grid,scratch.data()+slot_words);\n"
    return harness[:start]+drive+harness[harness.index("    assert(next==bits);", start):]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable signal checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--arm", choices=signal.ARMS)
    cli.add_argument("--relay", action="store_true")
    cli.add_argument("--point", choices=moved.POINTS)
    args = cli.parse_args()
    for arm in ([args.arm] if args.arm else signal.ARMS):
        for point in ([args.point] if args.point else moved.POINTS):
            with TemporaryDirectory() as tmp:
                check(Path(tmp), arm, point, relay=args.relay)
