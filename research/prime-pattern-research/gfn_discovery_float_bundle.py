"""Derive the 11-field control and 8-field integer rows from the timed K source."""

from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_five_sources import _replace


HEADER = "gfn_skipped_pair_transform.cuh"
DEPENDENCIES = ("gfn_parity_oriented.cuh", "gfn_parity_dither_ntt.h")


ENTRY_POINTS = """
__global__ void __launch_bounds__(256,3) middle(U* dst, const U* src, const Bank* roots) {
    __shared__ TileWord scratch[1088];
    transform_row<fields>(dst,src,roots,blockIdx.y,blockIdx.x,threadIdx.x,scratch);
}

// One aligned group of eight warps owns barrier 2 and its own scratch.
__device__ __forceinline__ void integer_row(U* dst, const U* src, const Bank* roots,
                                            int field, int block, int lane, TileWord* scratch) {
    transform_row<8>(dst,src,roots,field,block,lane,scratch);
}

__global__ void __launch_bounds__(256,3) eight(U* dst, const U* src, const Bank* roots) {
    __shared__ TileWord scratch[1088];
    integer_row(dst,src,roots,blockIdx.y,blockIdx.x,threadIdx.x,scratch);
}
"""


def transform(source):
    # Keep K's column kernels and arithmetic. The compact row can also
    # share a block with other warps that do not participate in its barrier.
    source = _replace(source, "template<int From, int To>\nPAIR_INLINE void reorder",
                      "template<int Planes, int From, int To>\nPAIR_INLINE void reorder")
    source = _replace(source, "    else __syncthreads();", """    else if constexpr (Planes==8)
        asm volatile("barrier.sync 2, 256;" ::: "memory");
    else __syncthreads();""")
    first = source.index("PAIR_INLINE int tile_offset")
    kernel = source.index("__global__ void __launch_bounds__(256,3) middle", first)
    end = source.index("\n#endif\n} // namespace detail", kernel)
    launch = source.index("#if defined(__CUDACC__)", end)
    tail = source.index("} // namespace folded_transform", launch)

    offset = _replace(source[first:kernel], "8*fields*16384", "8*Planes*16384")
    offset = "template<int Planes>\n"+offset
    row = source[source.index("    const int physical =", kernel):end]
    row = _replace(row, "physical_row(blockIdx.x)", "physical_row(block)")
    row = _replace(row, "(permuted/32)*fields", "(permuted/32)*Planes")
    row = _replace(row, "S(data[pos+tile_offset(", "S(src[pos+tile_offset<Planes>(")
    row = _replace(row, "data[pos+tile_offset(", "dst[pos+tile_offset<Planes>(")
    assert row.count("reorder<") == 4
    row = row.replace("reorder<", "reorder<Planes,")
    signature = """template<int Planes>
PAIR_INLINE void transform_row(U* dst, const U* src, const Bank* roots,
                               int field, int block, int lane, TileWord* scratch) {
"""
    return source[:first]+offset+signature+row+"\n"+ENTRY_POINTS+source[end:launch]+source[tail:]


def integer_sources():
    from gfn_discovery_match_t4 import manifest
    from gfn_discovery_middle_reuse_native import MANIFEST
    from gfn_discovery_middle_reuse_t4 import Trial

    original = Trial.payload()
    if manifest(original) != MANIFEST:
        raise ValueError("K comparison source changed")
    return {HEADER: transform(original[HEADER]), **{key: original[key] for key in DEPENDENCIES}}


def check_slots(folder, source):
    """Evaluate the emitted offsets against the untiled logical row on the CPU."""
    begin = source.index("template<int Planes>\nPAIR_INLINE int tile_offset")
    offset = source[begin:source.index("template<int Planes>\nPAIR_INLINE void transform_row", begin)]
    begin = source.index("    const int physical = physical_row(block);")
    coords = source[begin:source.index("    const Bank* table", begin)]
    read = source.split("S(src[pos+", 1)[1].split("]", 1)[0]
    write = source.split("dst[pos+", 1)[1].split("]", 1)[0]
    probe = """
#include <cassert>
#include "gfn_skipped_pair_transform.cuh"
namespace folded_transform::detail {
OFFSET
template<int Planes>
void check() {
    bool seen[512]{};
    for (int block=0; block<512; ++block) {
        const int r = block%2 ? 511-block/2 : block/2;
        assert(!seen[r]);
        seen[r] = true;
        const int branch = 16*(r%32)+r/32;
        for (int field=0; field<Planes; ++field) {
            bool used[2][4096]{};
            for (int lane=0; lane<256; ++lane) {
                COORDS
                assert(physical==r && row==512+branch);
                const int outer = lane ^ ((((lane>>3)^(lane>>5))&1)*40);
                for (int i=0; i<16; ++i) {
                    const int at[] = {pos+READ, pos+WRITE};
                    const int masks[] = {4*(branch%4),8*(branch%2)};
                    for (int back=0; back<2; ++back) {
                        const int col = 256*(i^masks[back])+outer;
                        assert(!used[back][col]);
                        used[back][col] = true;
                        const int line = (col/32*Planes+field)*512+r;
                        assert(at[back]==32*line+col%32);
                        assert(at[back]%8==lane%8);
                    }
                }
            }
        }
    }
}
}
int main() {
    folded_transform::detail::check<11>();
    folded_transform::detail::check<8>();
}
"""
    for key, value in (("OFFSET", offset.replace("PAIR_INLINE", "inline")), ("COORDS", coords),
                       ("READ", read), ("WRITE", write)):
        probe = _replace(probe, key, value)
    binary = folder/"slots"
    run(["clang++", "-std=c++17", "-O2", "-I", folder, "-x", "c++", "-", "-o", binary],
        input=probe, text=True, check=True, timeout=30)
    run([binary], check=True, timeout=30)
    print("Checked aligned read and write slots", 2*(11+8)*(1<<21))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable source and slot checks")
    with TemporaryDirectory() as tmp:
        directory = Path(tmp)
        data = integer_sources()
        for name, text in data.items():
            (directory/name).write_text(text)
        check_slots(directory, data[HEADER])
