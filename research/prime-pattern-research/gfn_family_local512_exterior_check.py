"""Replay the paired d=484 middle and exterior against the materialized integer oracle."""

import re
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

import gfn_family_local512_exterior as exterior
from gfn_discovery_parity_chain import ROOT, compile_staged
from gfn_discovery_parity_kernel import kernel, rounded
from gfn_discovery_resident import prepare_host
from gfn_family_local512_native import panels
from gfn_five_sources import _replace


def middle_ports(header):
    """Expose the kernel's actual 64-bit loads and stores around the lane replay."""
    start = header.index("__launch_bounds__(512,1) middle(")
    body = header[start : header.index("\n}", start)]
    indices = body[body.index("    const int b =") : body.index("    TileWord* scratch")]
    indices += body[body.index("    const int base =") : body.index("    S rows[2][16]")]
    load = body[body.index("    #pragma unroll") : body.index("    #pragma unroll\n    for (int pass")]
    store = body[body.rindex("    #pragma unroll") :]
    assert load.count("__builtin_memcpy") == store.count("__builtin_memcpy") == 1
    return (
        """
namespace packed_transform::detail {
template<bool Load>
void transfer(U* data, Tile (&tiles)[2][2]) {
"""
        + indices
        + """
    assert(pos == paired_exterior::image(blockIdx.y,physical,col));
    assert(reinterpret_cast<uintptr_t>(data+pos)%8==0);
    S* rows[] = {tiles[0][b][lane].data(), tiles[1][b][lane].data()};
    if constexpr (Load) {
"""
        + load
        + """
    } else {
"""
        + store
        + """
    }
}
} // namespace packed_transform::detail
"""
    )


def selected_panels(skew):
    outer = "skew" if skew else "outer"
    needed = {outer, "packed"}
    if skew:
        needed.add("wide_packed")
    selected = {}
    for name, source in panels():
        if name in needed:
            selected[name] = source
            if selected.keys() == needed:
                break
    packed = selected["packed"]
    # Undo just NVCC's two byte casts to recover the original vector kernel.
    prior = _replace(packed[rounded.LAYOUT], "reinterpret_cast<const uint8_t*>(ptr)", "ptr")
    prior = _replace(prior, "reinterpret_cast<uint8_t*>(ptr)", "ptr")
    digest = sha256(prior.encode()).hexdigest()
    assert digest == "7df633777e47d5318d9b58233a1787e5321b3a76d2fc6ff9bc1bfd398fe08e91"
    if not skew:
        return selected[outer], packed

    # Only the two guarded device instructions may differ. Keep the complete
    # wide header for compilation so the host takes its own fallback branches.
    wide = selected["wide_packed"]
    host = wide[rounded.LAYOUT]
    for op, marker in (
        (
            'asm volatile("ld.global.u64 %0, [%1];" : "=l"(pair) : "l"(ptr) : "memory");',
            "&pair,__builtin_assume_aligned",
        ),
        (
            'asm volatile("st.global.u64 [%0], %1;" :: "l"(ptr), "l"(pair) : "memory");',
            "__builtin_assume_aligned(reinterpret_cast<uint8_t*>",
        ),
    ):
        (line,) = [line for line in host.splitlines() if marker in line]
        host = _replace(host, f"#if defined(__CUDA_ARCH__)\n        {op}\n#else\n{line}\n#endif", line)
    assert (wide | {rounded.LAYOUT: host}) == packed
    return selected[outer], wide


def address_trace(phase):
    """Log every real subscript in a separate, instrumented phase."""
    phase = _replace(phase, "PAIR_STEP void phase(", "inline void trace_phase(")
    phase = _replace(
        phase, "ColumnWords* sent, bool capture", "ColumnWords* sent, bool capture, Trace& trace"
    )
    phase, count = re.subn(r"\bscratch\[([^\]\n]+)\]", r"scratch[trace(\1)]", phase)
    assert count == 96
    return phase


def stage(folder, skew=False):
    # Preserve the baseline host's independent ordinary-pitch column reader.
    prepare_host(folder, False, "four")
    data, packed = selected_panels(skew)
    for name in (rounded.ARITHMETIC, "gfn_dither_ntt.h"):
        assert (folder / name).read_text() == data[name] == packed[name]
    for name in (kernel.PLAN, kernel.CARRY):
        assert (folder / name).read_text() == data[name]
    (folder / "paired_phase.inc").write_text(data["paired_phase.inc"])
    (folder / "trace_phase.inc").write_text(address_trace(data["paired_phase.inc"]))

    header = packed[rounded.LAYOUT]
    print("Native middle header", sha256(header.encode()).hexdigest())
    (folder / "packed.cuh").write_text(
        header.replace("namespace pair_transform", "namespace packed_transform")
    )
    host = (ROOT / "gfn_family_local512_pair_middle.cpp").read_text()
    methods = host[host.index("#define METHODS") : host.index("METHODS(Baseline")]
    methods += "METHODS(Pair, packed_transform)\n#undef METHODS\n"
    (folder / "middle.inc").write_text(methods + middle_ports(header))

    # The host drives each cooperative phase to its own fence. Preserve the
    # standalone format conversions and replay their shared tile barriers.
    source = data[exterior.HEADER]
    start = source.index("#if defined(__CUDACC__) || defined(__CUDA__)\ntemplate<bool Before")
    source = source[:start] + source[source.index("// Disjoint buffers", start) :]
    source = _replace(source, "#endif\n} // namespace paired_exterior", "} // namespace paired_exterior")
    source += f"\nstatic_assert(paired_exterior::group=={1088 if skew else 1024});\n"
    (folder / "exterior.hpp").write_text(source)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable source and arithmetic checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--skew", action="store_true", help="Replay padded shared rows and wide 64-bit ports"
    )
    args = parser.parse_args()
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        stage(folder, args.skew)
        compile_staged(folder, source=Path(__file__).with_suffix(".cpp"))
