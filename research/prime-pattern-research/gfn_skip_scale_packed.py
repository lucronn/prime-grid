"""Generate matched 40-block GFN rings with two S forward fields in eight-column pieces."""

from pathlib import Path

from gfn_five_sources import _replace
import gfn_skip_scale_native as native


def columns(source):
    """Apply the split bank permutation only to the cooperative columns."""
    start = source.index("template<bool Inverse, bool Held>\nPAIR_INLINE void ring_columns")
    end = source.index("__global__ void __launch_bounds__(256,3) middle", start)
    body = source[start:end]
    header = """template<int Stride>
PAIR_INLINE int packed_slot(int lane, int reg) {
    // Raw bit 11 belongs to the register at stride 256 and to the lane at 16.
    const int extra = Stride == 256 ? (reg & 8) : ((lane >> 4) & 8);
    return column_slot<Stride>(lane,reg) ^ extra;
}

"""
    body = _replace(body, "const Bank* table, S* scratch) {",
                    "const Bank* table, S* scratch, int lane, bool narrow) {")
    body = _replace(body, "    const int lane = threadIdx.x;\n", "")
    assert body.count("column_slot<") == 4 and body.count("^slot<") == 64
    body = body.replace("column_slot<", "packed_slot<").replace("^slot<", "^packed_slot<")
    assert body.count("__syncthreads();") == 2
    body = body.replace("__syncthreads();", """if (narrow) asm volatile("barrier.sync 3, 256;" ::: "memory");
        else asm volatile("barrier.sync 1, 512;" ::: "memory");""")
    return source[:start]+header+body+source[end:]


PIPELINE = """constexpr int block_threads = 2*threads;
constexpr int shared_bytes = 2*sizeof(Storage);
constexpr int carry_blocks = rows/warps;
static_assert(block_threads == 1024 && shared_bytes == 65536);
static_assert(column_blocks == 22 && carry_blocks == 32 && blocks == 40);

template<int A>
__global__ void __launch_bounds__(block_threads,1) pipeline(
        U* work, U* scratch, const Bank* roots, const uint16_t* draws, const uint8_t* parity, uint8_t* next) {
    static_assert(A == 1 || A == 3);
    extern __shared__ Storage storage[];
    const auto grid = cooperative_groups::this_grid();
    const int id = blockIdx.x;
    const int physical = threadIdx.x;
    const bool upper = physical >= threads;
    const bool carry = upper && id < carry_blocks;
    const int lane = virtual_lane(physical%threads,upper);
    S edge = 0;
    #pragma unroll 1
    for (int epoch=0; epoch<tiles+2; ++epoch) {
        if (epoch) grid.sync();
        if (carry) {
            if (epoch >= 1 && epoch <= tiles) {
                CarryStorage& state = storage[1].carry;
                if (epoch == 1) {
                    initialize<A>(work,draws,state,id*warps,parity);
                    edge = BOOTSTRAP;
                }
                const int t = epoch-1;
                advance<A>(work,scratch+(t%slots)*fields*plane,draws,state,id*warps,t,parity,next,edge);
            }
        } else if (physical < threads+threads/2) {
            // Lower blocks 0..21 invert all fields. 22..31 forward T, 32..39 forward S[0..3].
            // Upper quarter blocks 32..39 forward S[4..5]. Every forward holds tile 127 at entry.
            const bool invert = id < column_blocks;
            const int piece = invert ? id : (id < carry_blocks ? id-10 : id-carry_blocks);
            const int field = upper ? 4+(id-carry_blocks)/4 : piece/2;
            const int offset = upper ? 8*(id&3) : 16*(piece&1);
            U* wide = work+field*length+offset;
            const Bank* bank = roots+field;
            S* tile = storage[upper].column;
            using pair_transform::detail::ring_columns;
            if (invert && epoch < tiles-1) {
                U* dst = scratch+((epoch%slots)*fields+field)*plane+offset;
                ring_columns<true,false>(dst,wide+epoch*width,bank,tile,lane,upper);
            } else if (!invert && epoch == 0) {
                U* last = wide+(tiles-1)*width;
                ring_columns<true,true>(last,last,bank,tile,lane,upper);
            } else if (!invert && epoch >= 2) {
                const int t = epoch-2;
                const U* src = scratch+((t%slots)*fields+field)*plane+offset;
                ring_columns<false,false>(wide+t*width,src,bank,tile,lane,upper);
            }
        }
    }
}
} // namespace ring
"""


def pipeline(source, scaled):
    text = source[:source.index("template<int A>\n__global__")]
    text = _replace(text, "2*column_blocks+rows/warps", "40")
    text = _replace(text, "blocks == 76", "blocks == 40")
    assert text.count("const int lane = threadIdx.x;") == 2
    text = text.replace("const int lane = threadIdx.x;", "const int lane = threadIdx.x%threads;")
    text = _replace(text, "__syncthreads();", 'asm volatile("barrier.sync 2, 512;" ::: "memory");')
    split = Path(__file__).with_name("gfn_ring_split.cuh").read_text()
    lane = split[split.index("// Eight consecutive columns"):split.index("SPLIT_HELPER Ports ports")]
    lane = _replace(lane, "SPLIT_HELPER", "__device__ __forceinline__")
    edge = "edge" if scaled else "hi"
    index = "(physical%threads)/width" if scaled else "width+(physical%threads)/width"
    return text+lane+_replace(PIPELINE, "BOOTSTRAP", f"state.{edge}[{index}]")


def sources(point, *, scaled=True):
    data = native.sources(point) if scaled else native.wings.sources("wings", point)
    layout = "gfn_pair_transform.cuh"
    data[layout] = columns(data[layout])
    data[native.ring.HEADER] = pipeline(data[native.ring.HEADER], scaled)
    assert set(data) == set(native.ring.FILES)
    return data
