#pragma once
#include <stdint.h>

#if defined(__CUDACC__) || defined(__CUDA__)
#include <cuda_runtime.h>
#define DRAW_INLINE __host__ __device__ __forceinline__
#else
#define DRAW_INLINE inline
#endif

namespace draw_expand {
constexpr unsigned size = 1u << 21;

template<unsigned G>
struct Layout {
    static_assert(G == 128 || G == 256);
    static constexpr int bits = G == 128 ? 7 : 8;
    static constexpr unsigned coefficients = G == 128 ? 4 : 6;
    static constexpr unsigned groups = size/G;
    static constexpr unsigned seed_words = coefficients*groups;
};

namespace detail {
using U = uint32_t;

// Multiply two independent bytes by X modulo X^8+X^4+X^3+X^2+1.
DRAW_INLINE U times_x(U word) {
    return ((word & 0x7f7fu) << 1) ^ (((word >> 7) & 0x0101u)*0x1du);
}

// The bits of x select the basis elements X^i. Frobenius powers are
// linear. The mixed terms of x^(1+2^k) are X^(i+2^k j)+X^(j+2^k i).
template<int Degree, int Bits>
DRAW_INLINE void add_term(U coefficient, U* linear, U* mixed) {
    constexpr int length = Degree*(Bits-1)+1;
    U powers[length];
    powers[0] = coefficient;
    #pragma unroll
    for (int i=1; i<length; ++i) powers[i] = times_x(powers[i-1]);
    #pragma unroll
    for (int i=0; i<Bits; ++i) {
        linear[i] ^= powers[Degree*i];
        if constexpr (Degree == 3 || Degree == 5) {
            #pragma unroll
            for (int j=0; j<i; ++j) {
                mixed[i*(i-1)/2+j] ^= powers[i+(Degree-1)*j] ^ powers[j+(Degree-1)*i];
            }
        }
    }
}

// Setting the highest bit only changes the constant and linear terms.
template<int Bits, unsigned Stride>
DRAW_INLINE void emit(uint16_t* dst, U base, const U* linear, const U* mixed) {
    if constexpr (Bits == 1) {
        dst[0] = uint16_t(base);
        dst[Stride] = uint16_t(base ^ linear[0]);
    } else {
        constexpr int i = Bits-1;
        emit<i,Stride>(dst,base,linear,mixed);
        U next[i];
        #pragma unroll
        for (int j=0; j<i; ++j) next[j] = linear[j] ^ mixed[i*(i-1)/2+j];
        emit<i,Stride>(dst+(1u << i)*Stride,base ^ linear[i],next,mixed);
    }
}
template<unsigned G, unsigned OutputStride>
DRAW_INLINE void column(const uint16_t* seed, uint16_t* draws) {
    constexpr unsigned stride = Layout<G>::groups;
    constexpr int bits = Layout<G>::bits;
    uint32_t linear[bits] = {};
    uint32_t mixed[bits*(bits-1)/2] = {};
    add_term<1,bits>(seed[stride],linear,mixed);
    add_term<2,bits>(seed[2*stride],linear,mixed);
    add_term<3,bits>(seed[3*stride],linear,mixed);
    if constexpr (G == 256) {
        add_term<4,bits>(seed[4*stride],linear,mixed);
        add_term<5,bits>(seed[5*stride],linear,mixed);
    }
    emit<bits,OutputStride>(draws,seed[0],linear,mixed);
}
} // namespace detail

// One group is one column. Input is coefficient-major, output is x-major.
// The caller supplies independent uniform words in a disjoint input buffer.
template<unsigned G>
DRAW_INLINE void expand_group(const uint16_t* seed, uint16_t* draws, unsigned group) {
    detail::column<G,Layout<G>::groups>(seed+group,draws+group);
}

// A CPU thread stages 32 columns at a time so that writes to the final
// strided rows transfer whole 64-byte lines instead of isolated halfwords.
template<unsigned G>
inline void expand_host(const uint16_t* seed, uint16_t* draws) {
    constexpr unsigned width = 32;
    constexpr unsigned groups = Layout<G>::groups;
    alignas(64) uint16_t tile[G*width];
    for (unsigned start=0; start<groups; start+=width) {
        for (unsigned i=0; i<width; ++i)
            detail::column<G,width>(seed+start+i,tile+i);
        for (unsigned x=0; x<G; ++x)
            for (unsigned i=0; i<width; ++i)
                draws[x*groups+start+i] = tile[x*width+i];
    }
}

#if defined(__CUDACC__) || defined(__CUDA__)
template<unsigned G>
__global__ void expand(const uint16_t* __restrict__ seed, uint16_t* __restrict__ draws) {
    const unsigned group = blockIdx.x*blockDim.x+threadIdx.x;
    if (group < Layout<G>::groups) expand_group<G>(seed,draws,group);
}

template<unsigned G>
inline void launch(const uint16_t* seed, uint16_t* draws) {
    constexpr unsigned threads = 128;
    expand<G><<<Layout<G>::groups/threads,threads>>>(seed,draws);
}
#endif
} // namespace draw_expand
#undef DRAW_INLINE
