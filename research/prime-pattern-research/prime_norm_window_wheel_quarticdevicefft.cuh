#pragma once

#ifndef QUARTIC_HOST_TEST
#include <cuda_runtime.h>
#endif

// Include after the qgpu Montgomery field primitives.
namespace qgpu {
namespace fft512_detail {

template<auto P, bool fold = false>
BOTH void four(Pair& a, Pair& b, Pair& c, Pair& d) {
    const Pair even = add<P>(a, c);
    const Pair odd = add<P>(b, d);
    const Pair difference = sub<P>(a, c);
    // i*(b-d) has real part d.y-b.y. Reverse the subtraction directly.
    const Pair rotated = fold ? Pair{sub<P>(d.y, b.y), sub<P>(b.x, d.x)}
                              : times_i<P>(sub<P>(b, d));
    a = add<P>(even, odd);
    b = add<P>(difference, rotated);
    c = sub<P>(even, odd);
    d = sub<P>(difference, rotated);
}

template<bool inverse, auto P, bool fold = false>
BOTH void eight(Pair (&v)[8], U cosine) {
    four<P,fold>(v[0], v[2], v[4], v[6]);
    four<P,fold>(v[1], v[3], v[5], v[7]);

    // roots[64] = cosine * (1+i). Use the opposite sign on the third
    // rotation and exchange the two outputs of that butterfly.
    const Pair e0 = v[0], e1 = v[2], e2 = v[4], e3 = v[6];
    const Pair o0 = v[1];
    const Pair o1 = mul<P>(Pair{sub<P>(v[3].x, v[3].y), add<P>(v[3].x, v[3].y)}, cosine);
    const Pair o2 = fold ? v[5] : times_i<P>(v[5]);
    const Pair o3 = mul<P>(Pair{add<P>(v[7].x, v[7].y), sub<P>(v[7].y, v[7].x)}, cosine);

    // Reversing output indices modulo eight gives the unnormalized adjoint.
    v[0] = add<P>(e0, o0);
    v[4] = sub<P>(e0, o0);
    v[inverse ? 7 : 1] = add<P>(e1, o1);
    v[inverse ? 3 : 5] = sub<P>(e1, o1);
    if constexpr (fold) {
        v[inverse ? 6 : 2] = {sub<P>(e2.x, o2.y), add<P>(e2.y, o2.x)};
        v[inverse ? 2 : 6] = {add<P>(e2.x, o2.y), sub<P>(e2.y, o2.x)};
    } else {
        v[inverse ? 6 : 2] = add<P>(e2, o2);
        v[inverse ? 2 : 6] = sub<P>(e2, o2);
    }
    v[inverse ? 5 : 3] = sub<P>(e3, o3);
    v[inverse ? 1 : 7] = add<P>(e3, o3);
}

template<bool inverse, U P>
BOTH void rotate(Pair (&v)[8], unsigned step, const Pair* roots) {
    // The negative indices select the conjugate powers from the same table.
    #pragma unroll
    for (unsigned j = 1; j < 8; ++j) {
        const unsigned exponent = step*j;
        v[j] = mul<P>(v[j], roots[inverse ? ((512u-exponent) & 511u) : exponent]);
    }
}

BOTH U cosine64(const Pair* roots) { return roots[64].x; }

#ifdef QUARTIC_TURN
BOTH U cosine64(const Turn* roots) { return roots->real[64]; }

template<bool inverse, auto P>
BOTH void rotate(Pair (&v)[8], unsigned step, const Turn* roots) {
    #pragma unroll
    for (unsigned j = 1; j < 8; ++j)
        v[j] = turn_product<inverse,P>(v[j],step*j,roots);
}
#endif

} // namespace fft512_detail

#ifndef QUARTIC_HOST_TEST
// Exactly 64 lanes. Each owns row[lane + 64*j] on entry and exit.
// Scratch holds 512 Pairs. Synchronize before reusing it after the call.
// The root table represents w^j in Montgomery form, w^128 = i.
template<bool inverse, auto P, bool fold = false, class Table>
__device__ __forceinline__ void fft512(Pair (&v)[8], Pair* shared, const Table* roots) {
    const unsigned lane = threadIdx.x;
    const unsigned low = lane & 7u;
    const unsigned high = lane >> 3;
    const U cosine = fft512_detail::cosine64(roots);

    // Time index x + 8*y + 64*z, frequency a + 8*b + 64*c.
    // z -> a. Send (x,y,a) to lane x + 8*a, local slot y.
    fft512_detail::eight<inverse, P, fold>(v, cosine);
    #pragma unroll
    for (unsigned a = 0; a < 8; ++a)
        shared[low + 8*a + 64*high] = v[a];
    __syncthreads();
    #pragma unroll
    for (unsigned y = 0; y < 8; ++y)
        v[y] = shared[lane + 64*y];

    // y -> b with phase w^(8*a*y). Wait for both warps to consume
    // the first transpose before overwriting any part of the tile.
    fft512_detail::rotate<inverse, P>(v, 8*high, roots);
    fft512_detail::eight<inverse, P, fold>(v, cosine);
    __syncthreads();

    // Send (x,a,b) to lane a + 8*b, slot x. XOR makes the eight
    // 16-byte accesses of each 128-byte transaction use distinct banks.
    #pragma unroll
    for (unsigned b = 0; b < 8; ++b)
        shared[(high ^ low) + 8*b + 64*low] = v[b];
    __syncthreads();
    #pragma unroll
    for (unsigned x = 0; x < 8; ++x)
        v[x] = shared[(lane ^ x) + 64*x];

    // x -> c with phase w^((a + 8*b)*x).
    fft512_detail::rotate<inverse, P>(v, lane, roots);
    fft512_detail::eight<inverse, P, fold>(v, cosine);
}

template<bool inverse, U P>
__global__ __launch_bounds__(64, 8)
void rows512Kernel(Pair* data, const Pair* __restrict__ roots) {
    __shared__ Pair shared[512];
    Pair* row = data + 512ull*blockIdx.x;
    Pair v[8];
    #pragma unroll
    for (unsigned j = 0; j < 8; ++j)
        v[j] = row[threadIdx.x + 64*j];
    fft512<inverse, P>(v, shared, roots);
    #pragma unroll
    for (unsigned j = 0; j < 8; ++j)
        row[threadIdx.x + 64*j] = v[j];
}

template<bool inverse, U P>
inline void rows512(Pair* data, int rows, const Pair* roots) {
    if (rows > 0) rows512Kernel<inverse, P><<<rows, 64>>>(data, roots);
}
#endif

} // namespace qgpu
