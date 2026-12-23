"""Check rolling signed-carry records on the full held-out transform shapes."""

from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_five_sources import _replace
from gfn_warp_floor import layout, octet, quartet, rounded, vector


def replay(folder):
    compiler = [*quartet.COMPILER, "-I", folder, "-I", rounded.ROOT]
    (folder/rounded.ARITHMETIC).write_text(rounded.arithmetic())
    (folder/rounded.LAYOUT).write_text(layout(forward=True, inverse=True))
    host = folder/quartet.TRANSFORM.name
    host.write_text(vector.host_source(octet.host_source()))
    obj = folder/"columns.o"
    run([*compiler, "-DDITHER_COMBINED", "-c", host, "-o", obj], check=True, timeout=40)

    source = quartet.CONNECTED.read_text()
    step = "template<int Multiplier>\nvoid step("
    source = _replace(source, step, '#include "gfn_warp_ring_host.h"\n\n'+step)
    before, rest = source.split(step)
    rest = _replace(rest, "    state.swap(output);",
                    "    row_ring::check<Multiplier>(state,draws,output);\n    state.swap(output);")
    connected = folder/quartet.CONNECTED.name
    connected.write_text(before+step+rest)
    for shift, d in ((4, 55_826_137_939), (1, 425_666_959_249)):
        rounded.stage_grid(folder, d, shift)
        plan = quartet.plan(d, shift, omitted_scale=4)
        (folder/rounded.paired.carry.PLAN).write_text(plan)
        flags = [f"-DPACKED_D={d}ULL", f"-DGFN_BASE_SHIFT={shift}"]
        run([*compiler, *flags, "-isystem", "/opt/homebrew/include", "-L/opt/homebrew/lib",
             connected, obj, "-lgmpxx", "-lgmp", "-o", folder/"check"], check=True, timeout=40)
        run([folder/"check"], check=True, timeout=90)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable coefficient comparisons")
    with TemporaryDirectory() as tmp:
        replay(Path(tmp))
