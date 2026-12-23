// Inserted after the carry helpers, inside namespace ring.
#if defined(__CUDACC__) || defined(__CUDA__)
#define RETIMED __device__ __forceinline__
#else
#define RETIMED inline
#endif
using ColumnBank = pair_transform::detail::ColumnBank;
constexpr int epochs = 144;
constexpr int directions = 20;
constexpr int block_threads = 2*threads;
constexpr int shared_bytes = 2*sizeof(Storage);
static_assert(blocks==2*directions && slots==4 && threads==512 && shared_bytes==65536);

struct Ports {
    U* dst;
    const U* src;
    int field;
    bool inverse;
    bool held;
};

RETIMED Ports ports(U* work, U* scratch, int id, int epoch) {
    // Forward roles use two otherwise empty epochs to invert tile 127.
    const bool held = id<directions && epoch<2;
    const bool inverse = held || id>=directions;
    const int first = column_blocks*(tiles-1);
    int task;
    if (held) {
        task = first+epoch*directions+id;
    } else if (inverse) {
        task = epoch*directions+id-directions;
        if (task>=first) return {};
    } else {
        if (epoch<3) return {};
        task = (epoch-3)*directions+id;
    }
    if (task>=tiles*column_blocks) return {};
    const int t = task/column_blocks;
    const int field = (task%column_blocks)/2;
    const int offset = 16*(task%2);
    U* wide = work+field*length+t*width+offset;
    U* narrow = scratch+((t%slots)*fields+field)*plane+offset;
    if (inverse) return {held ? wide : narrow,wide,field,true,held};
    return {wide,narrow,field,false,false};
}

RETIMED int carry_tile(int epoch) {
    if (epoch<2) return -1;
    const int u = epoch-2;
    const int tile = u-u/11;
    return u%11==10 || tile>=tiles ? -1 : tile;
}

#if defined(__CUDACC__) || defined(__CUDA__)
template<bool Inverse, bool Held>
RETIMED void column(Ports task, const ColumnBank* bank, S* shared, int lane) {
    using pair_transform::detail::column_phase;
    const S q = bank->first[0].value;
    column_phase<true,Inverse,Held>(task.dst,task.src,bank,q,shared,lane);
    asm volatile("barrier.sync 1, 512;" ::: "memory");
    column_phase<false,Inverse,Held>(task.dst,task.src,bank,q,shared,lane);
}

template<int A>
__global__ void __launch_bounds__(block_threads,1) pipeline(
        U* work, U* scratch, const ColumnBank* roots, const uint16_t* draws) {
    static_assert(A==1 || A==3);
    extern __shared__ Storage storage[];
    const auto grid = cooperative_groups::this_grid();
    const int id = blockIdx.x;
    const int lane = threadIdx.x;
    #pragma unroll 1
    for (int epoch=0; epoch<epochs; ++epoch) {
        if (epoch) grid.sync();
        if (lane<threads) {
            const auto task = ports(work,scratch,id,epoch);
            if (task.src) {
                const auto* bank = roots+task.field;
                S* tile = storage[0].column;
                if (!task.inverse) column<false,false>(task,bank,tile,lane);
                else if (task.held) column<true,true>(task,bank,tile,lane);
                else column<true,false>(task,bank,tile,lane);
            }
        } else if (id<rows/warps) {
            const int t = carry_tile(epoch);
            if (t>=0) {
                CarryStorage& state = storage[1].carry;
                if (!t) initialize<A>(work,draws,state,id*warps);
                U* current = scratch+(t%slots)*fields*plane;
                advance<A>(work,current,draws,state,id*warps,t);
            }
        }
    }
}
#endif
#undef RETIMED
} // namespace ring
