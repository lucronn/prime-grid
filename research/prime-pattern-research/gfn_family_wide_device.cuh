// Replaces the standalone passes in the offline, staged sm_75 comparison.
template<bool Inverse>
__global__ void __launch_bounds__(512,2) columns(U* dst, const U* src, const Bank* roots) {
    __shared__ S shared[8192];
    const int lane = threadIdx.x;
    const int tile = blockIdx.x/2;
    const int h = blockIdx.x%2;
    const int field = blockIdx.y;
    const int base = (tile*fields+field)*16384+32*h;
    const int input = Inverse ? base : field*size+4096*h+32*tile;
    wide::column<true,Inverse,Inverse ? 32 : 4096>(dst+base,src+input,roots+field,shared,lane);
    __syncthreads();
    wide::column<false,Inverse>(dst+base,src+input,roots+field,shared,lane);
}

template<int From, int To>
PAIR_INLINE void wide_exchange(S* x, TileWord* shared, int lane, int write, int read) {
    constexpr bool outer = From==256 || To==256;
    wide::transfer<From,true,outer>(x,shared,lane,write);
    if constexpr (outer) __syncthreads();
    else __syncwarp(0xffffffffu);
    wide::transfer<To,false,outer>(x,shared,lane,read);
}

__global__ void __launch_bounds__(512,2) middle(U* data, const Bank* roots) {
    __shared__ TileWord shared[2048];
    constexpr int pitch = fields*16384;
    const int lane = threadIdx.x;
    const int field = blockIdx.y;
    const int p = (blockIdx.x>>1)^((blockIdx.x&1) ? 255 : 0);
    const Bank* table = roots+field;
    U* base = data+field*16384;
    const S q = table->first[0].value;
    const int first = 512+2*p;
    const int row = first+((lane>>4)&1);
    const int sub = 16*first+lane/16;
    const int start = 256*first+lane;
    S x[16];
    wide::Pair values[8];
    if (p&2) wide::front<true,pitch>(values,base,table,p,lane);
    else wide::front<false,pitch>(values,base,table,p,lane);
    #pragma unroll
    for (int j=0; j<8; ++j) {
        const int i = j+(j&4);
        x[i] = values[j].keep;
        x[i+4] = __shfl_xor_sync(0xffffffffu,values[j].send,16);
    }
    run<false,4,512>(x,q,table,row);
    wide_exchange<256,16>(x,shared,lane,0,forward_mask(sub));
    run<false,4,8192>(x,q,table,sub);
    wide_exchange<16,1>(x,shared,lane,0,(start&2)*4);
    run<false,1,131072>(x,q,table,start);
    terminal(x,q,table,start);
    wide_exchange<1,16>(x,shared,lane,0,0);
    run<true,4,8192>(x,q,table,sub);
    wide_exchange<16,256>(x,shared,lane,inverse_mask(sub),0);
    run<true,4,512>(x,q,table,row);
    S peer[8];
    #pragma unroll
    for (int j=0; j<8; ++j) peer[j] = __shfl_xor_sync(0xffffffffu,x[j+8],16);
    wide::back<pitch>(base,table,p,lane,x,peer);
}
