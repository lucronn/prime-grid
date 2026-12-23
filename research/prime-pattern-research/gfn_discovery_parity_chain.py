"""Run the parity square via both the actual tiled schedule and serial field order."""

from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_discovery_direct_host import HOST
from gfn_discovery_parity_dense import constants, controls
from gfn_discovery_parity_kernel import ROOT, kernel, plan, rounded, sources
from gfn_discovery_parity_schedule import schedule
from gfn_discovery_shift_slice import host_layout
from gfn_five_sources import _replace
from gfn_skip_layers import padded_host


def cooperative_host():
    host = (ROOT/HOST).read_text().split("template<int A>\nvoid execute(")[0]
    host = _replace(host, "bootstrap, omit_low", "bootstrap")
    host = _replace(host, "std::array<U,fields*length>", "std::vector<U>")
    host = _replace(host, "std::array<uint16_t,length>", "std::vector<uint16_t>")
    host = _replace(host, "groups==2 && tiles==4", "groups==32 && tiles==128")
    host = _replace(host, "struct CarryGroup {", "using Bits = std::vector<uint8_t>;\nstruct CarryGroup {")
    host = _replace(host, "int g, int fault)", "int g, int fault, const Bits& bits)")
    host = _replace(host, "int g, int t)", "int g, int t, const Bits& bits, Bits& next)")
    host = _replace(host, "state,g*warps,edges[lane]);", "state,g*warps,edges[lane],bits.data());")
    host = _replace(host, "const auto first = direct::recover<A>(src,plane);", """
            const int index = (g*warps+warp)*pitch+t*width+c;
            const auto first = direct::recover<A>(src,plane,bits.data(),index);""")
    host = _replace(host, "state,g*warps,t,edges[lane]);",
                    "state,g*warps,t,edges[lane],bits.data(),next.data());")
    return host+"} // namespace\n"


def stage(folder, data=None):
    p = plan()
    controls(p)
    (folder/"parity_constants.hpp").write_text(constants(p))
    (folder/"parity_schedule.h").write_text(schedule(p))
    data = sources() if data is None else data.copy()
    data[rounded.LAYOUT] = host_layout(data[rounded.LAYOUT])
    data[kernel.RING] = _replace(data[kernel.RING],
                                 'asm volatile("barrier.sync 2, 512;" ::: "memory");', "return;")
    for name, source in data.items():
        (folder/name).write_text(source)
    host = padded_host(True, row=True).split("#ifdef DITHER_COMBINED")[0]
    (folder/"octet_host.hpp").write_text(_replace(host, "namespace {", "namespace transform {"))
    (folder/"cooperative_host.hpp").write_text(cooperative_host())

    chain = (ROOT/"gfn_discovery_direct_chain.h").read_text()
    chain = _replace(chain, "Image& out) {", "Image& out, const Bits& bits, Bits& next) {")
    chain = _replace(chain, "load<A>(data.data(),", "load<A>(data.data(),bits.data(),")
    chain = _replace(chain, "finish<A>(outputs[lane],out.data(),",
                     "finish<A>(outputs[lane],out.data(),next.data(),")
    (folder/"chain.hpp").write_text(chain)

    # Reuse the column exchanges, transposes and the shuffled dispatch replay.
    tiled = (ROOT/"gfn_discovery_shift_slice.cpp").read_text().split("template<int A>\nvoid internal(")[0]
    tiled = _replace(tiled, '#include "dense_reference.hpp"', '#include "chain.hpp"')
    tiled = _replace(tiled, "const Banks& table, const Draws& draws) {",
                     "const Banks& table, const Draws& draws, const Bits& bits, Bits& next) {")
    tiled = _replace(tiled, "seed+10*FIRST+A", "uint32_t(20261221946ULL+A)")
    tiled = _replace(tiled, "seed_group<A>(work,draws,g,0);", "seed_group<A>(work,draws,g,0,bits);")
    tiled = _replace(tiled, "step<A>(work,draws,g,t);", "step<A>(work,draws,g,t,bits,next);")
    (folder/"tiled.hpp").write_text(tiled+"} // namespace\n")


def replay(folder, data=None):
    stage(folder, data)
    compile_staged(folder)


def compile_staged(folder, *, source=Path(__file__).with_suffix(".cpp")):
    binary = folder/"parity_chain"
    run(["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
         "-fsanitize=undefined", "-fno-sanitize-recover=all", "-I", folder, "-I", ROOT,
         "-isystem", "/opt/homebrew/include", "-L/opt/homebrew/lib",
         source, "-lgmpxx", "-lgmp", "-o", binary],
        check=True, timeout=120)
    run([binary], check=True, timeout=300)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the full-length trajectory checks")
    with TemporaryDirectory() as tmp:
        replay(Path(tmp))
