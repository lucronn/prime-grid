// Every piece of an even/odd inverse has one owner for the entire launch.
// Pair it with the preceding forward, whose slot it reuses on the next turn.
template<int A>
__global__ void __launch_bounds__(threads,2) pipeline(
        U* work, U* scratch, const Bank* roots, const uint16_t* draws, const uint8_t* parity, uint8_t* next) {
    static_assert(A == 1 || A == 3);
    static_assert(tiles == 128 && column_blocks == 22 && slots == 3);
    __shared__ Storage a;
    const int id = blockIdx.x;
    const int lane = threadIdx.x;
    U* inverse = scratch+slot_words;
    U* carried = inverse+64;
    if (id == 0 && lane < 96) inverse[lane] = 0;
    cooperative_groups::this_grid().sync();

    if (id < 2*column_blocks) {
        const int bank = id >= column_blocks;
        const int piece = id-bank*column_blocks;
        const int field = piece/2;
        const int half = 16*(piece&1);
        U* wide = work+field*length+half;
        U* narrow = scratch+field*plane+half;
        U* produced = inverse+32*bank+piece;
        const Bank* table = roots+field;
        #pragma unroll 1
        for (int i=0; i<=tiles/2; ++i) {
            const int t = 2*i-bank;
            if (i < tiles/2) {
                // The held inverse at t=-1 belongs to tile 127 and its private slot.
                const int tile = t & (tiles-1);
                pair_transform::detail::ring_columns<true,false>(
                    narrow+tile_slot(tile)*fields*plane,wide+tile*width,table,a.column);
            }
            if constexpr (combine_wait) {
                if (i && lane < 32) pair_transform::detail::await_group<32,1>(carried,t);
                __syncthreads();
                if (i < tiles/2 && lane == 0) pair_transform::detail::publish(produced,i+1);
            } else {
                if (i < tiles/2) {
                    __syncthreads();
                    if (lane == 0) pair_transform::detail::publish(produced,i+1);
                }
                if (i) {
                    if (lane < 32) pair_transform::detail::await_group<32,1>(carried,t);
                    __syncthreads();
                }
            }
            if (i) {
                pair_transform::detail::ring_columns<false,false>(
                    wide+(t-1)*width,narrow+tile_slot(t-1)*fields*plane,table,a.column);
                // The next inverse writes just this lane's last 16 shared words.
                // The forward transpose already protects the prior narrow reads.
            }
        }
    } else {
        const int group = id-2*column_blocks;
        const int first_row = group*warps;
        if (lane < 32) {
            pair_transform::detail::await_group<fields,2>(inverse+33,1);
            __syncwarp(0xffffffffu);
        }
        if (lane >= 32 && lane < 64) pair_transform::detail::await_group<column_blocks,1>(inverse,1);
        initialize<A>(scratch+slots*fields*plane,draws,a.carry,first_row,parity,roots);
        S edge_correction = a.carry.edge[lane/width];
        #pragma unroll 1
        for (int t=0; t<tiles; ++t) {
            if (t > 0 && t < tiles-1) {
                if (lane < 32) pair_transform::detail::await_group<column_blocks,1>(inverse+32*(t&1),(t+3)/2);
                __syncthreads();
            }
            advance<A>(work,scratch+tile_slot(t)*fields*plane,draws,a.carry,first_row,t,parity,next,edge_correction);
            __syncthreads();
            if (lane == 0) pair_transform::detail::publish(carried+group,t+1);
        }
    }
}
} // namespace ring
