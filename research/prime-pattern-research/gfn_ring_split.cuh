// Inserted after the three-slot carry helpers, inside the pipeline namespace.
#if defined(__CUDACC__) || defined(__CUDA__)
#define SPLIT_HELPER __device__ __forceinline__
#else
#define SPLIT_HELPER inline
#endif

constexpr int block_threads = 2*threads;
constexpr int shared_bytes = 2*sizeof(Storage);
constexpr int full_pairs = column_blocks-2;
constexpr int carry_blocks = rows/warps;
static_assert(blocks == 2*full_pairs && blocks == carry_blocks+8);
static_assert(slots == 3 && block_threads == 1024 && shared_bytes == 65536);

struct Ports {
    U* dst;
    const U* src;
    int field;
    bool inverse;
    bool held;
};

// Eight consecutive columns use virtual lanes with bit 3 clear. Preserve
// bit 4 so the original xor-16 exchange stays entirely within one warp.
SPLIT_HELPER int virtual_lane(int u, bool narrow) {
    if (!narrow) return u;
    return (u&119) | ((u&8)<<4) | ((u&128)<<1);
}

SPLIT_HELPER Ports ports(U* work, U* scratch, int id, bool narrow, int epoch) {
    const int piece = narrow ? id-carry_blocks : id;
    const bool invert = piece < (narrow ? 4 : full_pairs);
    const int field = narrow ? fields-1 : (piece%full_pairs)/2;
    const int offset = narrow ? 8*(piece%4) : 16*(piece%2);
    if ((invert && epoch>=tiles-1) || (!invert && epoch==1)) return {};
    const bool held = !invert && epoch==0;
    const int tile = invert ? epoch : (held ? tiles-1 : epoch-2);
    U* wide = work+field*length+tile*width+offset;
    U* ring_slot = scratch+((tile%slots)*fields+field)*plane+offset;
    if (held) return {wide,wide,field,true,true};
    if (invert) return {ring_slot,wide,field,true,false};
    return {wide,ring_slot,field,false,false};
}

#if defined(__CUDACC__) || defined(__CUDA__)
template<bool Inverse, bool Held>
SPLIT_HELPER void column(Ports task, const Bank* bank, S* shared, int lane, bool narrow) {
    using pair_transform::detail::column_phase;
    const S q = bank->first[0].value;
    column_phase<true,Inverse,Held>(task.dst,task.src,bank,q,shared,lane);
    if (narrow) asm volatile("barrier.sync 3, 256;" ::: "memory");
    else asm volatile("barrier.sync 1, 512;" ::: "memory");
    column_phase<false,Inverse,Held>(task.dst,task.src,bank,q,shared,lane);
}

template<int A>
__global__ void __launch_bounds__(block_threads,1) pipeline(
        U* work, U* scratch, const Bank* roots, const uint16_t* draws) {
    static_assert(A==1 || A==3);
    extern __shared__ Storage storage[];
    const auto grid = cooperative_groups::this_grid();
    const int id = blockIdx.x;
    const int physical = threadIdx.x;
    const bool upper = physical>=threads;
    const bool carry = upper && id<carry_blocks;
    const int lane = virtual_lane(physical%threads,upper);
    #pragma unroll 1
    for (int epoch=0; epoch<tiles+2; ++epoch) {
        if (epoch) grid.sync();
        if (carry) {
            if (epoch>=1 && epoch<=tiles) {
                CarryStorage& state = storage[1].carry;
                if (epoch==1) initialize<A>(work,draws,state,id*warps);
                const int t = epoch-1;
                advance<A>(work,scratch+(t%slots)*fields*plane,draws,state,id*warps,t);
            }
        } else if (physical<threads+threads/2) {
            const auto task = ports(work,scratch,id,upper,epoch);
            if (task.src) {
                const auto* bank = roots+task.field;
                S* tile = storage[upper].column;
                if (!task.inverse) column<false,false>(task,bank,tile,lane,upper);
                else if (task.held) column<true,true>(task,bank,tile,lane,upper);
                else column<true,false>(task,bank,tile,lane,upper);
            }
        }
    }
}
#endif
#undef SPLIT_HELPER
} // namespace ring
