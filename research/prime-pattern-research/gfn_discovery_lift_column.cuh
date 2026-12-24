#pragma once
// First four retained layers and the opposite projection of a forward q packet.
#if defined(__CUDA__) || defined(__CUDACC__)
#include <cuda_runtime.h>
#define QC_INLINE __device__ __forceinline__
#else
#include <cstdint>
#define QC_INLINE inline
#endif

namespace q_column {
using S = int32_t;
using U = uint32_t;
using I = int64_t;

struct alignas(8) Root {
    S value;
    S quotient;
};

QC_INLINE S biased(S x, S q) {
    return S(U(x)-U(x >> 30)*U(q));
}

template<bool Round>
QC_INLINE S times(S x, Root w, S q) {
    const I bias = Round ? (I(1) << 31) : 0;
    const S quotient = S((I(x)*w.quotient+bias) >> 32);
    return S(U(x)*U(w.value)-U(quotient)*U(q));
}

template<int Groups>
QC_INLINE void split(S (&v)[16], const Root* roots, S q) {
    constexpr int half = 8/Groups;
    constexpr bool skip = (Groups == 1 || Groups == 4);
    #pragma unroll
    for (int group=0; group<Groups; ++group) {
        const Root w = roots[Groups-1+group];
        #pragma unroll
        for (int j=0; j<half; ++j) {
            const int index = 2*half*group+j;
            const S left = skip ? v[index] : biased(v[index],q);
            const S right = times<skip>(v[index+half],w,q);
            v[index] = (skip ? left : left-q)+right;
            v[index+half] = left-right;
        }
    }
}

// mode 0 starts with a compact field. Mode 1 uses ordinary signed words.
// Mode 2 expects each quarter j preweighted by rho^j in the carry.
// Its inputs must be bounded signed emissions or centered initial residues,
// with each even/odd pair sum fitting int32_t. Canonical residues can overflow.
template<int Mode, bool TileAligned=false>
QC_INLINE void packet(const S* input, S* output, I* partial, const S* weights,
                      const Root* roots, S q, int width, int pair, int lane) {
    constexpr int plane = Mode == 0 ? 128*32 : 512*32;
    const int column = lane%64;
    const int row = lane/64;
    const int start = (2*pair+column/32)*plane+32*row+column%32;
    const int stride = width/512;
    // At width 65536 each 32-column tile has its own weight. At the
    // original widths, several adjacent pairs broadcast the same weight.
    int first;
    if constexpr (TileAligned)
        first = row*128+2*pair+column/32;
    else
        first = row*stride+pair/(64/stride);
    S v[16];
    I left = 0, right = 0;
    #pragma unroll
    for (int i=0; i<16; ++i) {
        const S* src = input+start+256*i;
        if constexpr (Mode == 0) {
            v[i] = src[0];
        } else {
            S even, odd;
            if constexpr (Mode == 1) {
                even = biased(src[0]+times<true>(src[8192],roots[0],q),q);
                const S inner = src[4096]+times<true>(src[12288],roots[0],q);
                odd = times<false>(inner,roots[1],q);
            } else {
                even = biased(src[0]+src[8192],q);
                odd = biased(src[4096]+src[12288],q);
            }
            v[i] = (even-q)+odd;
            const I term = I(even-odd)*weights[first+8*stride*i];
            if (i < 8) left += term;
            else right += term;
        }
    }
    if constexpr (Mode != 0) {
        partial[pair*1024+lane] = left;
        partial[pair*1024+512+lane] = right;
    }
    split<1>(v,roots+2,q);
    split<2>(v,roots+2,q);
    split<4>(v,roots+2,q);
    split<8>(v,roots+2,q);
    #pragma unroll
    for (int i=0; i<16; ++i)
        output[(pair*16+i)*512+lane] = v[i];
}
} // namespace q_column

#if defined(__CUDA__) || defined(__CUDACC__)
template<int Mode>
__global__ void q_front(const int32_t* __restrict__ input, int32_t* __restrict__ output,
                        int64_t* __restrict__ partial, const int32_t* __restrict__ weights,
                        const q_column::Root* __restrict__ roots, int32_t q, int width) {
    q_column::packet<Mode>(input,output,partial,weights,roots,q,width,blockIdx.x,threadIdx.x);
}
#else
extern "C" void q_front_cpu(const int32_t* input, int32_t* output, int64_t* partial,
                            const int32_t* weights, const q_column::Root* roots,
                            int32_t q, int width, int mode) {
    for (int pair=0; pair<64; ++pair)
        for (int lane=0; lane<512; ++lane) {
            if (mode == 0)
                q_column::packet<0>(input,output,partial,weights,roots,q,width,pair,lane);
            else if (mode == 1)
                q_column::packet<1>(input,output,partial,weights,roots,q,width,pair,lane);
            else
                q_column::packet<2>(input,output,partial,weights,roots,q,width,pair,lane);
        }
}
#endif
#undef QC_INLINE
