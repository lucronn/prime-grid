// Inserted after the original column storage and carry helpers inside namespace ring.
#if defined(__CUDACC__) || defined(__CUDA__)
#define DUPLEX_INLINE __device__ __forceinline__
#else
#define DUPLEX_INLINE inline
#endif

struct Ports {
    U* dst;
    const U* src;
    bool inverse;
    bool held;
};

DUPLEX_INLINE Ports ports(U* work, U* scratch, int block, int half, int epoch) {
    const int field = block/2;
    const int offset = 16*(block%2);
    U* wide = work+field*length+offset;
    U* narrow = scratch+((epoch%slots)*fields+field)*plane+offset;
    if (half == 0) {
        if (epoch >= tiles-1) return {};
        return {narrow,wide+epoch*width,true,false};
    }
    if (epoch == 0) {
        U* last = wide+(tiles-1)*width;
        return {last,last,true,true};
    }
    if (epoch == 1) return {};
    return {wide+(epoch-2)*width,narrow,false,false};
}

#if defined(__CUDACC__) || defined(__CUDA__)
template<bool Before>
DUPLEX_INLINE void phase(Ports task, const Bank* bank, S q, S* values, int lane) {
    using pair_transform::detail::column_phase;
    if (!task.src) return;
    if (!task.inverse)
        column_phase<Before,false,false>(task.dst,task.src,bank,q,values,lane);
    else if (task.held)
        column_phase<Before,true,true>(task.dst,task.src,bank,q,values,lane);
    else
        column_phase<Before,true,false>(task.dst,task.src,bank,q,values,lane);
}

constexpr int block_threads = 2*threads;
constexpr int shared_bytes = 2*sizeof(Storage);
static_assert(shared_bytes == 65536 && block_threads == 1024 && slots == 2);

template<int A>
__global__ void __launch_bounds__(block_threads,1) pipeline(
        U* work, U* scratch, const Bank* roots, const uint16_t* draws) {
    static_assert(A == 1 || A == 3);
    extern __shared__ Storage storage[];
    const auto grid = cooperative_groups::this_grid();
    const int block = blockIdx.x;
    const int half = threadIdx.x/threads;
    const int lane = threadIdx.x%threads;
    Storage& local = storage[half];
    const Bank* bank = block < column_blocks ? roots+block/2 : nullptr;
    const S q = bank ? bank->first[0].value : 0;
    #pragma unroll 1
    for (int e=0; e<tiles+2; ++e) {
        if (e) grid.sync();
        if (block < column_blocks) {
            const Ports task = ports(work,scratch,block,half,e);
            phase<true>(task,bank,q,local.column,lane);
            // All lanes reach this site, including an idle half during fill or drain.
            __syncthreads();
            phase<false>(task,bank,q,local.column,lane);
        } else if (e >= 1 && e <= tiles) {
            const int first_row = (2*(block-column_blocks)+half)*warps;
            if (e == 1) initialize<A>(work,draws,local.carry,first_row);
            const int t = e-1;
            advance<A>(work,scratch+(t%slots)*fields*plane,draws,local.carry,first_row,t);
        }
    }
}
#endif
#undef DUPLEX_INLINE
} // namespace ring
