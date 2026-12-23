"""Generate and locally validate the four-tile retimed GFN kernel."""

from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_five_sources import _replace
import gfn_ring_duplex as replay
from gfn_ring_duplex import KERNEL, LAYOUT, ROOT, STUB, Trial, floor, kernel_bodies


CARRY = "gfn_dither_carry.cuh"
HEADER = "gfn_ring_stream.cuh"
UNIT = replay.UNIT.replace("ring::Bank", "ring::ColumnBank")

PACKED = r"""
struct ColumnBank {
    Root first[512];
    Root inverse[112];
    Root padding[16];
};
static_assert(sizeof(ColumnBank)==5120);

template<int Base, bool Back>
PAIR_INLINE Root load(const ColumnBank* table, int index, S) {
    static_assert(Base==1 || Base==2 || Base==32);
    if constexpr (Back) return table->inverse[inverse_start(Base)-length+index-Base];
    return table->first[index];
}

template<bool Stream>
PAIR_INLINE U column_read(const U* pointer) {
#if defined(__CUDA_ARCH__)
    if constexpr (Stream) return __ldcs(pointer);
#endif
    return *pointer;
}

template<bool Stream>
PAIR_INLINE void column_write(U* pointer, U value) {
#if defined(__CUDA_ARCH__)
    if constexpr (Stream) {
        __stcs(pointer,value);
        return;
    }
#endif
    *pointer = value;
}
"""

# Local Clang declarations substitute the CUDA intrinsics with explicit PTX.
OPERATORS = r"""
__device__ __forceinline__ unsigned __ldcs(const unsigned* p) {
    unsigned x;
    asm("ld.global.cs.u32 %0, [%1];" : "=r"(x) : "l"(p) : "memory");
    return x;
}
__device__ __forceinline__ uint16_t __ldcs(const uint16_t* p) {
    uint16_t x;
    asm("ld.global.cs.u16 %0, [%1];" : "=h"(x) : "l"(p) : "memory");
    return x;
}
__device__ __forceinline__ void __stcs(unsigned* p, unsigned x) {
    asm volatile("st.global.cs.u32 [%0], %1;" :: "l"(p), "r"(x) : "memory");
}
"""


def layout(source):
    text = replay.split_columns(source)
    start = text.index("template<bool Inverse, int Base, int Depth, int Group>")
    end = text.index("template<bool Inverse>\nPAIR_INLINE ColumnWords exchange", start)
    # Share all expressions with the ordinary columns. Deduce the table type.
    helpers = text[start:end].replace(">\nPAIR_INLINE", ", class Table>\nPAIR_INLINE")
    assert helpers.count("class Table>") == helpers.count("const Bank*") == 6
    text = text[:start]+PACKED+helpers.replace("const Bank*", "const Table*")+text[end:]
    start = text.index("PAIR_INLINE void column_phase")
    end = text.index("template<int From, int To>", start)
    body = _replace(text[start:end], "const Bank* table", "const ColumnBank* table")
    for i in range(16):
        src = f"(Inverse ? inside : outside)+{i}*32*input_pitch"
        dst = f"(Inverse ? outside : inside)+{i}*32*output_pitch"
        body = _replace(body, f"S(src[{src}])", f"S(column_read<Inverse>(src+{src}))")
        body = _replace(body, f"dst[{dst}] = U(x.r{i});",
                        f"column_write<Held || !Inverse>(dst+{dst},U(x.r{i}));")
    return text[:start]+body+text[end:]


def carry(source):
    """Use streaming reads for the bootstrap and the held input only."""
    start = source.index("template<bool Paired, int Multiplier>\nDITHER_STEP Slope lift(")
    stop = source.index("\n}", start)+2
    lift = _replace(source[start:stop], "Slope lift(", "Slope ring_lift(")
    lift = _replace(lift, "        x.t[j] = recover(src[j*n+i],", """        const U* ptr = src+j*n+i;
#if defined(__CUDA_ARCH__)
        const U value = n==size ? __ldcs(ptr) : *ptr;
#else
        const U value = *ptr;
#endif
        x.t[j] = recover(value,""")
    return source[:stop]+"\n\n"+lift+source[stop:]


def kernel(source, host=False):
    text = source[:source.index("template<int A>\n__global__")]
    text = _replace(text, "constexpr int slots = 3;", "constexpr int slots = 4;")
    text = _replace(text, "2*column_blocks+rows/warps", "40")
    text = _replace(text, "blocks == 76", "blocks == 40")
    text = text.replace("const int lane = threadIdx.x;", "const int lane = threadIdx.x%threads;")
    text = text.replace("dither_carry::lift<", "dither_carry::ring_lift<")
    text += (ROOT/HEADER).read_text()
    if host:
        return replay.host_helpers(text).replace("gfn_ring_duplex.cuh", HEADER)
    assert text.count("__syncthreads();") == 3 and text.count("draws[index]") == 2
    text = text.replace("__syncthreads();", 'asm volatile("barrier.sync 2, 512;" ::: "memory");')
    return text.replace("draws[index]", "__ldcs(draws+index)")


HOST_SCHEDULE = r"""
    std::vector<ColumnBank> packed(fields);
    for (int j=0; j<fields; ++j) {
        auto& dst = packed[j];
        std::copy_n(table[j].first,512,dst.first);
        std::copy_n(table[j].inverse,112,dst.inverse);
        assert(!std::memcmp(dst.first,table[j].first,sizeof(dst.first)));
        assert(!std::memcmp(dst.inverse,table[j].inverse,sizeof(dst.inverse)));
    }
    std::array<int,tiles*column_blocks> inverted{}, forwarded{};
    int carries = 0;
    for (int e=0; e<epochs; ++e) {
        std::shuffle(order.begin(),order.end(),random);
        const int t = carry_tile(e);
        if (t>=0) {
            assert(t==carries && e==t*column_blocks/20+2);
            ++carries;
        }
        for (int block : order) {
            const auto task = ports(work.data(),scratch.data(),block,e);
            if (task.src) {
                const U* wide = task.inverse ? task.src : task.dst;
                const ptrdiff_t offset = wide-work.data()-task.field*length;
                assert(offset>=0 && offset<pitch && offset%16==0);
                const int tile = offset/width;
                const int j = tile*column_blocks+2*task.field+(offset%width)/16;
                const bool held = tile==tiles-1 && task.inverse;
                assert(held==task.held);
                assert(e==(held ? (j%column_blocks)/20 : j/20+(task.inverse ? 0 : 3)));
                const U* local = task.inverse ? task.dst : task.src;
                const U* expected = scratch.data()+((tile%slots)*fields+task.field)*plane+offset%width;
                assert(local==(held ? wide : expected));
                ++(task.inverse ? inverted : forwarded)[j];
                S shared[8192];
                const auto* bank = packed.data()+task.field;
                dispatch<true>(task,bank,shared);
                dispatch<false>(task,bank,shared);
            }
            if (t<0 || block>=rows/warps) continue;
            auto& group = state[block];
            U* current = scratch.data()+(t%slots)*fields*plane;
            if (!t)
                for (int lane=threads; lane<2*threads; ++lane)
                    initialize<A>(work.data(),draws.data(),group,block*warps,lane);
            for (int pass=0; pass<3; ++pass)
                for (int lane=2*threads-1; lane>=threads; --lane)
                    advance<A>(work.data(),current,draws.data(),group,block*warps,t,lane,pass);
        }
    }
    assert(carries==tiles);
    for (int j=0; j<tiles*column_blocks; ++j)
        assert(inverted[j]==1 && forwarded[j]==1);
"""


def host_source(original):
    code = floor.vector.host_source(floor.octet.host_source()).split("#ifdef DITHER_COMBINED")[0]
    code = _replace(code, "    columns<true>(data,w);", "    // Keep the middle image.")
    code += '\n#include <cstring>\n#include <gfn_dither_carry.cuh>\n'+kernel(original, host=True)
    test = (ROOT/"gfn_ring_duplex_test.h").read_text()
    start = test.index("    for (int e=0; e<tiles+2; ++e)")
    end = test.index("\n}\n", start)
    return code+test[:start].replace("const Bank* bank", "const ColumnBank* bank")+HOST_SCHEDULE+test[end:]


def check(folder):
    data = Trial.payload()
    original = data[KERNEL]
    data[LAYOUT] = layout(data[LAYOUT])
    data[CARRY] = carry(data[CARRY])
    data[KERNEL] = kernel(original)
    for name, body in data.items():
        (folder/name).write_text(body)
    (folder/"cuda_runtime.h").write_text(floor.RUNTIME+floor.WARP+floor.EXTRA+OPERATORS)
    (folder/"cooperative_groups.h").write_text(STUB)
    checked = 0
    for name, body, ops in kernel_bodies(folder, UNIT):
        if "pipeline" not in name:
            continue
        barriers = [body.count(f"barrier.sync {index}, 512;") for index in (1, 2)]
        streamed = [ops[op] for op in ("ld.global.cs.u32", "st.global.cs.u32", "ld.global.cs.u16")]
        print("Virtual body, named barriers, stream load/store/draw", sum(ops.values()), barriers, streamed)
        assert min(barriers) > 0 and ops["bar.sync"] == ops["bar.warp.sync"] == 1
        assert min(streamed[:2]) >= 16 and streamed[2] == 2
        checked += 1
    assert checked == 2
    binary = folder/"check"
    run([*floor.quartet.COMPILER, "-I", folder, "-I", ROOT, "-x", "c++", "-", "-o", binary],
        cwd=folder, input=host_source(original), text=True, check=True, timeout=45)
    run([binary], check=True, timeout=90)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable validation")
    with TemporaryDirectory() as tmp:
        check(Path(tmp))
