// The natural boundary image remains in the reference layout. Pack
// once after the first columns and unpack before the final columns.
__global__ void chain_move(U* tiled, U* mapped, uint16_t* samples,
                           const uint16_t* draws, uint8_t* bits,
                           uint8_t* parity, bool entering) {
    const U i = blockIdx.x*blockDim.x+threadIdx.x;
    const U field = blockIdx.y*chain::plane;
    U& ordinary = tiled[chain::ordinary(i)+field];
    U& resident = mapped[chain::work_index(i)+field];
    const U k = chain::auxiliary(i);
    if (entering) {
        resident = ordinary;
        if (field==0) {
            samples[k] = draws[i];
            bits[k] = parity[i];
        }
    } else {
        ordinary = resident;
        if (field==0) parity[i] = bits[k];
    }
}

// Place both users of a 32-byte sector in a single eight-lane group.
// The original outer_lane helper already swaps bits 3 and 5.
__global__ void __launch_bounds__(256,3) chain_middle(U* data, const Bank* __restrict__ roots) {
    __shared__ TileWord scratch[1088];
    const int lane = threadIdx.x;
    const int outer = (lane&125) | ((lane&2)<<6) | ((lane&128)>>6);
    const int g = outer_lane(outer);
    const int field = blockIdx.y;
    const int physical = physical_row(blockIdx.x);
    const int row = row_start(physical);
    const int pos = ((g&127)*fields+field)*16384+physical*32+4*(g>>7);
    auto* vectors = reinterpret_cast<TileWord*>(data+pos);
    const Bank* table = roots+field;
    const S q = table->first[0].value;
    const int sub = row*16+lane/16;
    const int start = row*256+lane;
    S x[16];
    #pragma unroll
    for (int i=0; i<16; i+=4) {
        const TileWord v = vectors[(i^forward_mask(row))/2];
        #pragma unroll
        for (int j=0; j<4; ++j) x[i+j] = v.v[j];
    }
    run<false,4,512>(x,q,table,row);
    store_middle<256>(x,scratch,outer,0);
    __syncthreads();
    load_middle<16>(x,scratch,lane,forward_mask(sub));
    run<false,4,8192>(x,q,table,sub);
    reorder<16,1>(x,scratch,lane,0,(start&2)*4);
    run<false,1,131072>(x,q,table,start);
    terminal(x,q,table,start);
    reorder<1,16>(x,scratch,lane,0,0);
    run<true,4,8192>(x,q,table,sub);
    store_middle<16>(x,scratch,lane,inverse_mask(sub));
    __syncthreads();
    load_middle<256>(x,scratch,outer,0);
    run<true,4,512>(x,q,table,row);
    #pragma unroll
    for (int i=0; i<16; i+=4) {
        const TileWord v{{x[i],x[i+1],x[i+2],x[i+3]}};
        vectors[(i^inverse_mask(row))/2] = v;
    }
}
