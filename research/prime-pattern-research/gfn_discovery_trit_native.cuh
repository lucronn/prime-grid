#pragma once
#include <stdint.h>
#if defined(__CUDACC__)
#include <cuda_runtime.h>
#define TRIT_INLINE __host__ __device__ __forceinline__
#else
#define TRIT_INLINE inline
#endif

namespace trit {
using S = int32_t;
using U = uint32_t;
using I = int64_t;
using W = uint64_t;

struct Plan {
    S q[17], first[6][12], radix[6], output[12][6];
    S projection[12], emission[6][3], scalar[4];
};
static_assert(sizeof(Plan) == 201 * sizeof(S));
template<int A>
TRIT_INLINE constexpr Plan parameters();
#include "trit_plan.h"

TRIT_INLINE S high(S x, S y) {
#if defined(__CUDA_ARCH__)
    return __mulhi(x, y);
#else
    return S((I(x) * y) >> 32);
#endif
}

TRIT_INLINE S reduce(W x, S q) {
    const S low = S(U(x) * (2u - U(q)));
    return S(U(x >> 32) - U(high(low, q)));
}

// Pairs share the products of adjacent inputs. Accumulate modulo 2^64
// so that large partial sums can wrap before the cross terms cancel.
template<bool Pair, int N>
TRIT_INLINE W common(const S (&x)[N]) {
    W result = 0;
    if constexpr (Pair) {
        #pragma unroll
        for (int i = 0; i < N; i += 2)
            result += W(I(x[i]) * x[i+1]);
    }
    return result;
}

template<bool Pair, int N>
TRIT_INLINE W dot(const S (&x)[N], const S (&weights)[N], W shared) {
    W result = 0 - shared;
    if constexpr (Pair) {
        #pragma unroll
        for (int i = 0; i < N; i += 2) {
            const S left = S(U(x[i]) + U(weights[i+1]));
            const S right = S(U(x[i+1]) + U(weights[i]));
            result += W(I(left) * right) - W(I(weights[i]) * weights[i+1]);
        }
    } else {
        #pragma unroll
        for (int i = 0; i < N; ++i)
            result += W(I(x[i]) * weights[i]);
    }
    return result;
}

struct Packet {
    S p[5], h;
};
struct Projection {
    Packet packet;
    S residual;
};

template<int A, bool Pair>
TRIT_INLINE Projection recover(const U* src, int stride, U draw) {
    constexpr Plan b = parameters<A>();
    S x[12];
    #pragma unroll
    for (int i = 0; i < 12; ++i) x[i] = S(src[i*stride]);
    const W shared = common<Pair>(x);
    const W projected = dot<Pair>(x, b.projection, shared);
    Projection out;
    out.packet.h = S(U(projected >> 32) + (draw << 9)) >> 23;
    out.residual = S(U(projected >> 25) - (U(out.packet.h) << 30));
    #pragma unroll
    for (int j = 0; j < 5; ++j) {
        const W num = dot<Pair>(x, b.first[j], shared) + W(I(out.packet.h) * b.emission[j][0]);
        out.packet.p[j] = reduce(num, b.q[12+j]);
    }
    return out;
}

TRIT_INLINE Packet seed(Packet p, bool wrap) {
    if (wrap) {
        #pragma unroll
        for (int i = 0; i < 5; ++i) p.p[i] = S(0u - U(p.p[i]));
        p.h = -p.h;
    }
    return p;
}

template<int A, bool Pair, bool Weighted>
TRIT_INLINE void emit(const Projection& x, const Packet& prev, U* dst, int stride,
                      const S* __restrict__ weights, int lane) {
    constexpr Plan b = parameters<A>();
    S v[6];
    #pragma unroll
    for (int j = 0; j < 5; ++j) {
        const I num = I(S(dst[(12+j)*stride])) - I(b.radix[j]) * x.packet.p[j] + prev.p[j];
        v[j] = reduce(W(num), b.q[12+j]);
        dst[(12+j)*stride] = U(v[j]);
    }
    const S r = prev.h - b.scalar[0] * x.packet.h;
    const S groups = ((v[0] + v[1]) >> 7) + 37 * ((v[2] + v[3] + v[4]) >> 13);
    const S offset = groups + b.scalar[1] * r;
    const S scaled = high(x.residual, b.scalar[2]);
    v[5] = r + b.scalar[3] * ((scaled - (offset >> 9) + 2048) >> 12);
    const W shared = common<Pair>(v);
    #pragma unroll
    for (int j = 0; j < 12; ++j) {
        S word = reduce(dot<Pair>(v, b.output[j], shared), b.q[j]);
        if (Weighted && j >= 5) {
            const S factor = weights[(j-5)*8 + (lane & 7)];
            word = reduce(W(I(word) * factor), b.q[j]);
        }
        dst[j*stride] = U(word);
    }
}

struct alignas(16) Four { S a, b, c, d; };
struct alignas(8) Two { S e, h; };
struct Exchange {
    Four first[33*16];
    Two last[33*16];

    TRIT_INLINE void put(int i, const Packet& x) {
        first[i] = {x.p[0], x.p[1], x.p[2], x.p[3]};
        last[i] = {x.p[4], x.h};
    }

    TRIT_INLINE Packet get(int i) const {
        const auto a = first[i];
        const auto b = last[i];
        return {{a.a, a.b, a.c, a.d, b.e}, b.h};
    }
};
static_assert(sizeof(Exchange) == 12672);

TRIT_INLINE int slot(int warp, int col, int flip) {
    return 33*warp + (col ^ (31*flip));
}

#if defined(__CUDACC__)
// Compilation only. The integrated dispatch orders seed reads before
// overwriting the last tile. This isolated probe omits grid coordination.
template<int A, bool InputPair, bool OutputPair, bool Weighted>
__global__ __launch_bounds__(512, 2)
void probe(U* work, const uint16_t* draws, const S* __restrict__ weights) {
    constexpr int plane = 512*32, pitch = 4096, fields = 17;
    __shared__ Exchange exchange;
    const int first = 16*blockIdx.x;
    const int lane = threadIdx.x;
    const int warp = lane/32, col = lane%32;
    if (lane < 16) {
        const int row = first + lane;
        const U pos = (U(row*32)-1) & (plane-1);
        const U index = (U(row*pitch)-1) & (512*pitch-1);
        const auto x = recover<A, InputPair>(work + 127*fields*plane + pos, plane, draws[index]);
        exchange.put(33*lane, seed(x.packet, row == 0));
    }
    asm volatile("barrier.sync 2, 512;" ::: "memory");
    const int row = first + warp;
    #pragma unroll 1
    for (int t = 0; t < 128; ++t) {
        U* current = work + t*fields*plane + row*32 + col;
        const auto x = recover<A, InputPair>(current, plane, draws[row*pitch+t*32+col]);
        const int flip = t & 1;
        const int base = slot(warp, col, flip);
        exchange.put(base+1-flip, x.packet);
        __syncwarp(0xffffffffu);
        const Packet prev = exchange.get(base+flip);
        emit<A, OutputPair, Weighted>(x, prev, current, plane, weights, col);
        // No lane can overwrite this tile's packet before its reader is done.
        __syncwarp(0xffffffffu);
    }
}
#endif
} // namespace trit
#undef TRIT_INLINE
