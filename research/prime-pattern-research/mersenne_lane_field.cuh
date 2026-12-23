#pragma once

// Canonical components in F_P[i] with i^2 = -1. L is the binary row length.
constexpr unsigned P = (1u << 19) - 1;
constexpr unsigned L = 1u << 17;
constexpr unsigned M = 5*L;
constexpr unsigned N = 16*M;
constexpr unsigned EXP = 371326717;
struct alignas(8) Pair { unsigned a, b; };

#if defined(__CUDACC__) || defined(__CUDA__)
#define LANE_INLINE __host__ __device__ __forceinline__
#else
#define LANE_INLINE inline
#endif

LANE_INLINE unsigned reduce(unsigned x) { return x >= P ? x-P : x; }
LANE_INLINE unsigned neg(unsigned x) { return reduce(P-x); }

LANE_INLINE unsigned reduceProduct(unsigned long long x) {
    // x < 10 P^2 including five-term sums. The folds give < 11P then <= P+10.
    unsigned r = (unsigned(x) & P) + unsigned(x >> 19);
    return reduce((r & P) + (r >> 19));
}

LANE_INLINE Pair add(Pair x, Pair y) { return {reduce(x.a+y.a), reduce(x.b+y.b)}; }
LANE_INLINE Pair sub(Pair x, Pair y) { return {reduce(x.a+P-y.a), reduce(x.b+P-y.b)}; }
LANE_INLINE Pair conj(Pair x) { return {x.a, neg(x.b)}; }
LANE_INLINE Pair rotI(Pair x) { return {neg(x.b), x.a}; }
LANE_INLINE Pair half(Pair x) {
    return {(x.a+P*(x.a&1u)) >> 1, (x.b+P*(x.b&1u)) >> 1};
}
LANE_INLINE Pair mul(Pair x, Pair y) {
    const unsigned long long a = x.a, b = x.b;
    return {reduceProduct(a*y.a+1ull*P*P-b*y.b), reduceProduct(a*y.b+b*y.a)};
}

template<bool Packed>
struct Plane {
    unsigned* low;
    unsigned char* high;

    LANE_INLINE Pair read(unsigned i) const {
        if constexpr (Packed) {
            const unsigned l = low[i], h = high[i];
            return {(l&65535u) | ((h&7u)<<16), (l>>16) | ((h>>3)<<16)};
        } else {
            return reinterpret_cast<const Pair*>(low)[i];
        }
    }
    LANE_INLINE void write(unsigned i, Pair x) const {
        if constexpr (Packed) {
            low[i] = (x.a&65535u) | (x.b<<16);
            high[i] = static_cast<unsigned char>((x.a>>16) | ((x.b>>16)<<3));
        } else {
            reinterpret_cast<Pair*>(low)[i] = x;
        }
    }
};

#undef LANE_INLINE
