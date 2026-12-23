// Inside namespace ring. Launch all blocks cooperatively. The 96 counters
// follow the four scratch slots and belong to exactly one in-flight grid.
template<int A>
__global__ void __launch_bounds__(threads,2) pipeline(
        U* work, U* scratch, const Bank* roots, const uint16_t* draws, const uint8_t* parity, uint8_t* next) {
    static_assert(A == 1 || A == 3);
    __shared__ Storage a;
    const int id = blockIdx.x;
    const int lane = threadIdx.x;
    U* inverse = scratch+slot_words;
    U* forward = inverse+32;
    U* carried = forward+32;
    if (id == 0 && lane < 96) inverse[lane] = 0;
    cooperative_groups::this_grid().sync();

    if (id < 2*column_blocks) {
        const bool invert = id < column_blocks;
        const int piece = invert ? id : id-column_blocks;
        const int field = piece/2;
        const int half = 16*(piece&1);
        U* wide = work+field*length+half;
        U* narrow = scratch+field*plane+half;
        const Bank* bank = roots+field;
        if (invert) {
            #pragma unroll 1
            for (int t=0; t<tiles-1; ++t) {
                pair_transform::detail::ring_columns<true,false>(
                    narrow+tile_slot(t)*fields*plane,wide+t*width,bank,a.column,forward+piece,t);
                __syncthreads();
                if (lane == 0) pair_transform::detail::publish(inverse+piece,t+1);
            }
        } else {
            // Held inverse uses the private fourth slot, never a reused one.
            pair_transform::detail::ring_columns<true,false>(
                narrow+slots*fields*plane,wide+(tiles-1)*width,bank,a.column,forward+piece,-1);
            __syncthreads();
            if (lane == 0) pair_transform::detail::publish(forward+piece,1);
            #pragma unroll 1
            for (int t=0; t<tiles; ++t) {
                if (lane < 32) pair_transform::detail::await_group<32,1>(carried,t+1);
                __syncthreads();
                pair_transform::detail::ring_columns<false,false>(
                    wide+t*width,narrow+tile_slot(t)*fields*plane,bank,a.column,forward+piece,t);
            }
        }
    } else {
        const int group = id-2*column_blocks;
        const int first_row = group*warps;
        // Only warp zero reads bootstrap inputs. Warp one acquires tile 0.
        // The final block barrier in initialize fans out both acquisitions.
        if (lane < 32) {
            pair_transform::detail::await_group<fields,2>(forward+1,1);
            __syncwarp(0xffffffffu);
        }
        if (lane >= 32 && lane < 64) pair_transform::detail::await_group<column_blocks,1>(inverse,1);
        initialize<A>(scratch+slots*fields*plane,draws,a.carry,first_row,parity,roots);
        S edge_correction = a.carry.edge[lane/width];
        #pragma unroll 1
        for (int t=0; t<tiles; ++t) {
            if constexpr (!combine_wait) {
                if (t > 0 && t < tiles-1) {
                    if (lane < 32) pair_transform::detail::await_group<column_blocks,1>(inverse,t+1);
                    __syncthreads();
                }
            }
            advance<A>(work,scratch+tile_slot(t)*fields*plane,draws,a.carry,first_row,t,parity,next,edge_correction);
            if constexpr (combine_wait) {
                if (t < tiles-2 && lane < 32)
                    pair_transform::detail::await_group<column_blocks,1>(inverse,t+2);
            }
            __syncthreads();
            if (lane == 0) pair_transform::detail::publish(carried+group,t+1);
        }
    }
}
} // namespace ring
