"""Generate and check a two-slot cooperative boundary for the signed GFN square."""

from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from textwrap import indent

import gfn_ring_indices as indices
import gfn_warp_floor as floor
from gfn_dither_columns_ptx import kernel_bodies
from gfn_five_sources import _replace
from gfn_ring_banks import STUB, UNIT
from gfn_ring_sustained_t4 import KERNEL
from gfn_ring_t4 import Trial


ROOT = Path(__file__).resolve().parent
LAYOUT = floor.rounded.LAYOUT


def schedule(slots=2, paired=True, barrier=True, wrong_half=False, hold=True):
    """Track all half-column by 16-row pieces at each grid synchronization."""
    last = indices.LAST
    groups = range(32)
    contents = {("work", t, piece, group): ("input", t)
                for t in range(last+1) for piece in range(22) for group in groups}
    reused = 0
    for epoch in range(last+3):
        reads, writes = {}, {}

        def access(owner, region, tile, piece, group, stage, write=False):
            addr = (region, tile if region == "work" else tile % slots, piece, group)
            if write:
                assert addr not in writes
                writes[addr] = owner, (stage, tile)
            else:
                assert contents.get(addr) == (stage, tile)
                reads.setdefault(addr, set()).add(owner)

        for block in range(22):
            for half in (0, 1):
                owner = block if paired else block+22*half
                if half == 0 and epoch >= last or half == 1 and epoch == 1:
                    continue
                if half == 0 or epoch == 0:
                    t = last if half else epoch
                    target = "work" if t == last and hold else "ring"
                    for group in groups:
                        access(owner, "work", t, block, group, "input")
                        access(owner, target, t, block, group, "inverse", True)
                else:
                    t = epoch-2
                    piece = block ^ int(wrong_half)
                    for group in groups:
                        access(owner, "ring", t, piece, group, "carry")
                        access(owner, "work", t, piece, group, "output", True)

        if 1 <= epoch <= last+1:
            t = epoch-1
            for group in groups:
                owner = 22+group//2 if paired else 44+group
                for piece in range(22):
                    if t == 0 and piece % 2:
                        for prior in ((group-1) % 32, group):
                            access(owner, "work", last, piece, prior, "inverse")
                    access(owner, "work" if t == last else "ring", t, piece, group, "inverse")
                    access(owner, "ring", t, piece, group, "carry", True)
        for addr, (owner, value) in writes.items():
            if addr in reads:
                assert reads[addr] == {owner}
                if value[0] == "inverse" and addr[0] == "ring":
                    assert barrier
                    reused += 1
            contents[addr] = value

    assert all(value == ("output", key[1]) for key, value in contents.items() if key[0] == "work")
    assert reused == (125*22*32 if slots == 2 else 0)
    return reused*16*16


def controls():
    schedule(slots=3, paired=False)
    for mutation in (dict(slots=1), dict(paired=False), dict(barrier=False),
                     dict(wrong_half=True), dict(hold=False)):
        indices.reject(schedule, **mutation)
    indices.columns()
    indices.records()
    print("Words sharing a block barrier, rejected schedules", schedule(), 5)


def split_columns(source):
    """Factor the existing two directional barriers into one unconditional site."""
    start = source.index("template<bool Inverse, bool Held>\nPAIR_INLINE void ring_columns")
    end = source.index("__global__ void __launch_bounds__(256,3) middle", start)
    header, paths = source[start:end].split("    x.r0 = S(src[")
    load, paths = ("    x.r0 = S(src["+paths).split("    if constexpr (!Inverse) {\n")
    forward, paths = paths.split("    } else {\n")
    inverse, tail = paths.split("    }\n    dst[")
    store = "    dst["+tail.rsplit("}", 1)[0]
    assert load.count("src[") == store.count("dst[") == 16
    header = header.replace("template<bool Inverse, bool Held>",
                            "template<bool Before, bool Inverse, bool Held>")
    header = _replace(header, "ring_columns(U* dst, const U* src, const Bank* table, S* scratch)",
                      """column_phase(U* dst, const U* src, const Bank* table, S q, S* scratch, int lane
#if !defined(__CUDACC__) && !defined(__CUDA__)
                              , ColumnWords* sent, bool capture
#endif
                              )""")
    header = _replace(header, "    const int lane = threadIdx.x;\n", "")
    header = _replace(header, "    const S q = table->first[0].value;\n", "")

    def direction(body):
        before, after = body.split("        __syncthreads();\n")
        address, = [line for line in before.splitlines(True) if "const int load =" in line]
        before = before.replace(address, "")
        assert before.count("scratch[") == after.count("scratch[") == 16
        return ("        if constexpr (Before) {\n"+indent(before, "    ")+
                "        } else {\n"+indent(address+after, "    ")+"        }\n")

    phase = (header+"    if constexpr (Before) {\n"+indent(load, "    ")+"    }\n"
             "    if constexpr (!Inverse) {\n"+direction(forward)+"    } else {\n"+
             direction(inverse)+"    }\n    if constexpr (!Before) {\n"+indent(store, "    ")+"    }\n}\n")
    for flag, incoming, outgoing in (("false", "x", "y"), ("true", "y", "x")):
        line = f"            {outgoing} = exchange<{flag}>({incoming},lane);"
        phase = _replace(phase, line, f"""#if defined(__CUDACC__) || defined(__CUDA__)
{line}
#else
            if (capture) {{
                sent[lane] = {incoming};
                return;
            }}
            {outgoing} = exchange<{flag}>({incoming},lane,sent[lane^16]);
#endif""")
    # Place both helpers on the host side as well, for the lane replay.
    source = source[:start]+source[end:]
    base = source.index("template<int Stride>\nPAIR_INLINE int column_slot")
    stop = source.index("template<bool Inverse>\n__global__", base)
    slot = source[base:stop]
    source = source[:base]+source[stop:]
    marker = "#if defined(__CUDACC__) || defined(__CUDA__)\ntemplate<int From, int To>"
    return _replace(source, marker, slot+phase+"\n"+marker)


def kernel(source):
    start = source.index("template<int A>\n__global__")
    common = source[:start]
    common = _replace(common, "constexpr int slots = 3;", "constexpr int slots = 2;")
    common = _replace(common, "2*column_blocks+rows/warps", "column_blocks+rows/(2*warps)")
    common = _replace(common, "blocks == 76", "blocks == 38")
    assert common.count("const int lane = threadIdx.x;") == 2
    common = common.replace("const int lane = threadIdx.x;", "const int lane = threadIdx.x%threads;")
    return common+(ROOT/"gfn_ring_duplex.cuh").read_text()


def host_helpers(source):
    """Replay the original carry one barrier-delimited pass at a time."""
    text = source[source.index("namespace ring {"):source.index("// Inserted after")]
    text = text.replace("__device__ __forceinline__", "inline")
    text = text.replace("const int lane = threadIdx.x%threads;", "const int lane = physical%threads;")
    text = _replace(text, "CarryStorage& a, int first_row) {",
                    "CarryStorage& a, int first_row, int physical) {")
    text = _replace(text, "CarryStorage& a, int first_row, int t) {",
                    "CarryStorage& a, int first_row, int t, int physical, int pass) {")
    text = _replace(text, "        __syncwarp(0xffffffffu);", "        // Run the even lane first.")
    text = _replace(text, "    __syncthreads();\n}", "    // All lanes finish before advance.\n}")
    assert text.count("__syncthreads();") == 2
    for step in range(2):
        text = text.replace("__syncthreads();", f"if (pass == {step}) return;", 1)
    return text+'\n#include "gfn_ring_duplex.cuh"\n'


def column_probe(paired):
    """Compile each active path separately so counts are per invocation."""
    source = UNIT
    for label, flags in [("forward", "false,false"), ("inverse", "true,false"), ("held", "true,true")]:
        source += f"""
namespace ring {{
__global__ void probe_{label}(U* dst, const U* src, const Bank* bank) {{
    __shared__ Storage a;
"""
        if paired:
            source += f"""
    __builtin_assume(src != nullptr);
    const Ports task{{dst,src,{flags}}};
    const S q = bank->first[0].value;
    phase<true>(task,bank,q,a.column,threadIdx.x);
    __syncthreads();
    phase<false>(task,bank,q,a.column,threadIdx.x);
"""
        else:
            source += f"    pair_transform::detail::ring_columns<{flags}>(dst,src,bank,a.column);\n"
        source += "}\n}\n"
    return source


def check_path(name, body, ops):
    """The straight-line path has 16 data loads plus q and 31 root pairs."""
    assert not any(op.startswith("bra") for op in ops)
    assert "@" not in body and ops["bar.sync"] == 1
    before, after = body.split("bar.sync")
    assert before.count("ld.global.b32") == 17 and "st.global" not in before
    assert after.count("st.global.b32") == 16 and "ld.global.b32" not in after
    memory = {op: n for op, n in ops.items() if op.startswith(("ld.global", "st.global",
                                                            "ld.shared", "st.shared"))}
    assert memory == {"ld.global.b32": 17, "ld.global.v2.b32": 31, "st.global.b32": 16,
                      "ld.shared.b32": 16, "st.shared.b32": 16}, (name, memory)
    assert ops["shfl.sync.bfly.b32"] == 8
    return name.split("probe_")[1].split("E")[0]


def static_and_host(folder):
    data = Trial.payload()
    for name, body in data.items():
        (folder/name).write_text(body)
    (folder/"cuda_runtime.h").write_text(floor.RUNTIME+floor.WARP+floor.EXTRA)
    (folder/"cooperative_groups.h").write_text(STUB)
    for paired in (False, True):
        if paired:
            (folder/LAYOUT).write_text(split_columns(data[LAYOUT]))
            (folder/KERNEL).write_text(kernel(data[KERNEL]))
        counts = []
        paths = set()
        for name, body, ops in kernel_bodies(folder, column_probe(paired)):
            if "probe_" in name:
                paths.add(check_path(name, body, ops))
            if "pipeline" not in name:
                continue
            assert ops["bar.warp.sync"] == 1
            counts.append(sum(ops.values()))
            print("Paired, body, block and warp barriers, shuffles", paired, counts[-1],
                  ops["bar.sync"], ops["bar.warp.sync"], ops["shfl.sync.bfly.b32"])
            assert ops["bar.sync"] == (5 if paired else 7)
        assert len(counts) == 2
        assert paths == {"forward", "inverse", "held"}
        print("Matched data and table access counts for", sorted(paths))
    code = floor.vector.host_source(floor.octet.host_source())
    code = code.split("#ifdef DITHER_COMBINED")[0]
    code = _replace(code, "    columns<true>(data,w);", "    // Leave the middle image for both paths.")
    code += '\n#include <gfn_dither_carry.cuh>\n'
    code += host_helpers((folder/KERNEL).read_text())
    code += '\n#include "gfn_ring_duplex_test.h"\n'
    binary = folder/"check"
    run([*floor.quartet.COMPILER, "-I", folder, "-I", ROOT, "-x", "c++", "-", "-o", binary],
        cwd=folder, input=code, text=True, check=True, timeout=45)
    run([binary], check=True, timeout=90)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable schedule and arithmetic checks")
    controls()
    with TemporaryDirectory() as temp:
        static_and_host(Path(temp))
