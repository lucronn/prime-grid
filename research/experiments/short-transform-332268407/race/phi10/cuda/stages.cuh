// A column is 4 channels of 256 entries, per field. Put all four
// components of each signed row in one thread before the first shuffle.
namespace transform {
constexpr int width = 4096;
constexpr int pitch = 64*width;

__device__ __forceinline__ int address(int block, int lane) {
    return block*8 + (lane/8)*width + lane%8;
}

template<bool Inverse>
__device__ __forceinline__ void twist(U* x, int pos, U q, Coefficients weights) {
    const Mix mix(q,weights);
    #pragma unroll
    for (int j=0; j<4; ++j) mix.apply<Inverse>(x+j,(pos+j*pitch)%5);
}

// Original packed order within each 256-row channel. Adjacent pairs
// process complementary rows whose forward and inverse root tables match.
__device__ __forceinline__ int row_index(int block) {
    return (block>>3)^((block&1) ? 255 : 0);
}

__device__ __forceinline__ int physical(int block) {
    const int row = row_index(block);
    const int channel = (block>>1)&3;
    return (row%16)*64+channel*16+row/16;
}

template<bool Inverse, class Field>
__device__ __forceinline__ void upper(U* x, Field f, const typename Field::Root* w, int lane) {
    run<4,Inverse,16>(x,f,w,16+(lane/8)%16);
}

template<class Field>
__device__ __forceinline__ void center(U* x, Field f, const typename Field::Root* w, int row, int lane) {
    const int start = row*256+lane;
    run<3,false,65536>(x,f,w,start);
    fold(x,f,w,start);
    run<3,true,65536>(x,f,w,start);
}
}
