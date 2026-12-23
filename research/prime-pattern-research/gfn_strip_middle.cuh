#pragma once

// Include after gfn_tail.cu. The ninth column level leaves 512 rows of
// length 8192. Split each once more to reuse the original packed roots.
namespace gfn_strip {

__device__ __forceinline__ void middle_half(uint32_t* x, uint32_t* scratch, int lane,
                                            int row, lazy::Shoup field, const uint2* w) {
    lazy::run<4,false,1024>(x,field,w,row);
    transform::reorder<256,16,1>(x,scratch,lane);
    lazy::run<4,false,16384>(x,field,w,row*16+lane/16);
    transform::reorder<16,1,1>(x,scratch,lane);

    constexpr int base = 262144;
    const int start = row*256+lane;
    lazy::run<3,false,base>(x,field,w,start);
    #pragma unroll
    for (int pair=0; pair<8; ++pair) {
        const uint2 t = w[start+(3+pair/2)*base];
        gfn_tail::square<2>(x+2*pair,field.q,t.x,t.y,pair&1);
    }
    lazy::run<3,true,base>(x,field,w,start);
    transform::reorder<1,16,1>(x,scratch,lane);
    lazy::run<4,true,16384>(x,field,w,row*16+lane/16);
    transform::reorder<16,256,1>(x,scratch,lane);
    lazy::run<4,true,1024>(x,field,w,row);
}

__global__ void __launch_bounds__(256,2) middle(uint32_t* data, const uint2* table) {
    __shared__ uint32_t scratch[4096];
    const int lane = threadIdx.x;
    const int physical = (blockIdx.x >> 1) ^ ((blockIdx.x & 1) ? 511 : 0);
    const int logical = (physical%64)*8 + physical/64;
    const int pos = blockIdx.y*transform::size + physical*8192 + lane;
    const lazy::Shoup field(lazy::moduli[blockIdx.y]);
    const auto* w = table + blockIdx.y*lazy::length;
    uint32_t x[32];
    #pragma unroll
    for (int i=0; i<32; ++i) x[i] = data[pos+i*256];

    const uint2 root = w[512+logical];
    #pragma unroll
    for (int i=0; i<16; ++i) field.apply<false>(x[i],x[i+16],root);

    // Every reorder starts with a block barrier before writing scratch.
    // That also protects the last reads from the previous half.
    middle_half(x,   scratch,lane,1024+2*logical,field,w);
    middle_half(x+16,scratch,lane,1025+2*logical,field,w);

    // Complementary rows have root product -1. Shoup's inverse uses b-a.
    const uint2 opposite = w[1023-logical];
    #pragma unroll
    for (int i=0; i<16; ++i) field.apply<true>(x[i],x[i+16],opposite);
    #pragma unroll
    for (int i=0; i<32; ++i) data[pos+i*256] = x[i];
}
} // namespace gfn_strip
