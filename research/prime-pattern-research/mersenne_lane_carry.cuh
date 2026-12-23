#pragma once

#include "mersenne_lane_field.cuh"

// One thread owns both components of all eight positions in an M19 bucket.
// Each pair has an independent zero incoming carry in this stage benchmark.
namespace lane_carry {
using i64 = long long;
using u64 = unsigned long long;
struct alignas(16) Limbs { u64 a, b; };
struct alignas(16) Digits { i64 a, b; };

constexpr unsigned bucketStep = 2*M;
constexpr unsigned expRemainder = EXP % N;
constexpr u64 p61 = (1ull << 61) - 1;
constexpr unsigned invQ = 325856;
static_assert(EXP / N == 35 && EXP % 8 == 5 && N % 19 == 2);
static_assert(L % 5 == 2 && M == 5*L && N == 16*M);
static_assert(61425ull * invQ % P == 1);

#if defined(__CUDACC__) || defined(__CUDA__)
#define CARRY_INLINE __host__ __device__ __forceinline__
#else
#define CARRY_INLINE inline
#endif

struct Phase {
    unsigned first, wideCount, weight;
};

CARRY_INLINE Phase phase(unsigned f) {
    const unsigned first = f / bucketStep;
    const unsigned sub = f - first*bucketStep;
    return {first, expRemainder/bucketStep + (sub < expRemainder%bucketStep), (10*sub)%19};
}

// In phase order the eight shifts are 0,12,5,17,10,3,15,8. The first
// three have three-bit slots and the other five have two-bit slots.
CARRY_INLINE unsigned shift(unsigned slot) {
    return (slot*12)%19;
}

constexpr unsigned biasWord() {
    unsigned bias = 0;
    for (unsigned slot = 0; slot < 8; ++slot)
        bias += (slot < 3 ? 4u : 2u) << ((slot*12)%19);
    return bias;
}
constexpr unsigned packedBias = biasWord();

// x need not be canonical. The two parts sum to x*2^s modulo P.
CARRY_INLINE unsigned rotate(unsigned x, unsigned s) {
    return ((x << s) & P) + (x >> (19-s));
}

template<bool Correct>
CARRY_INLINE i64 crt(unsigned a, u64 b) {
    // (2^31-1)^(-1) = 2^31+1 mod 2^61-1. Fold before centering.
    const u64 d = b + p61 - a;
    const u64 v = d + ((d << 31) & p61) + (d >> 30);
    const i64 t = i64((v & p61) + (v >> 61));
    constexpr i64 limit = Correct ? i64(p61)-1 : i64(p61/2);
    return t > limit ? t - i64(p61) : t;
}

CARRY_INLINE unsigned foldCRT(unsigned a, u64 t, unsigned slot) {
    // Here t is canonical, and P31 = 4095 mod P. The product plus a
    // fits in uint32 even with one redundant M19 limb after folding.
    const unsigned sum = (unsigned(t)&P) + (unsigned(t >> 19)&P)
                       + (unsigned(t >> 38)&P) + unsigned(t >> 57);
    const unsigned v = a + 4095*((sum&P) + (sum >> 19));
    return rotate((v&P) + (v >> 19), shift(slot));
}

CARRY_INLINE unsigned decode(unsigned raw, unsigned known, Phase phase) {
    const unsigned unweighted = rotate(raw, 19-phase.weight);
    const unsigned difference = unweighted + P - reduce((known&P) + (known >> 19));
    return reduceProduct(u64(difference)*invQ + packedBias);
}

CARRY_INLINE int lift(unsigned packed, unsigned slot) {
    const unsigned half = slot < 3 ? 4 : 2;
    return int((packed >> shift(slot)) & (2*half-1)) - int(half);
}

struct Split { i64 digit, carry; };

template<int Scale = 1>
CARRY_INLINE Split carry(unsigned a, i64 t, int h, unsigned bits, i64 incoming) {
    static_assert(Scale == 1 || Scale == 3);
    // c = (t-h)(2^31-1) + a + h(2^92-2^61). Keep the upper terms
    // in carry units. Even at scale 3, |u| <= 3*(2^61+4) and the
    // incoming carry is below 2^60 at this exponent.
    const i64 u = Scale*(t-h);
    const i64 half = 1ll << (bits-1);
    const i64 mask = 2*half-1;
    const i64 low = i64((u64(u) << 31) & u64(mask)) + Scale*i64(a) - u + incoming;
    const i64 biased = low + half;
    const i64 upper = (u >> (bits-31)) + (biased >> bits);
    const i64 correction = Scale*i64(h)*((1ll << (92-bits)) - (1ll << (61-bits)));
    return {(biased & mask)-half, upper + correction};
}

CARRY_INLINE unsigned foldDigit(i64 value, unsigned slot) {
    const unsigned r = (unsigned(value)&P) + unsigned(i64(P) + (value >> 19));
    return rotate(r, shift(slot));
}

CARRY_INLINE unsigned reweight(unsigned sum, Phase phase) {
    return reduce(rotate(reduce((sum&P) + (sum >> 19)), phase.weight));
}

#undef CARRY_INLINE
} // namespace lane_carry

#if defined(__CUDACC__) || defined(__CUDA__)
template<bool Correct, bool Packed>
__global__ void laneCarry(const unsigned* n31, const unsigned long long* n61,
                          Plane<Packed> inverse, Plane<Packed> next,
                          long long* digits, long long* outgoing) {
    using namespace lane_carry;
    const unsigned a = blockIdx.x*blockDim.x + threadIdx.x;
    if (a >= M) return;
    const unsigned column = a % L;
    const unsigned j = column + L*((3*(a/L + 5 - column%5))%5);
    const unsigned f = unsigned((2ull*j*(N-expRemainder)) % N);
    const Phase even = phase(f);
    const Phase odd = phase(f + (f < expRemainder ? N : 0u) - expRemainder);
    Pair small[8];
    Digits high[8];
    Pair known{}, packed{}, fresh{};

    #pragma unroll
    for (unsigned t = 0; t < 8; ++t) {
        const unsigned pos = a + t*M;
        small[t] = reinterpret_cast<const Pair*>(n31)[pos];
        const Limbs large = reinterpret_cast<const Limbs*>(n61)[pos];
        high[t] = {crt<Correct>(small[t].a, large.a), crt<Correct>(small[t].b, large.b)};
        if constexpr (Correct) {
            known.a += foldCRT(small[t].a, high[t].a, (even.first + 3*t)&7);
            known.b += foldCRT(small[t].b, high[t].b, (odd.first + 3*t)&7);
        }
    }
    if constexpr (Correct) {
        const Pair raw = inverse.read(a);
        packed = {decode(raw.a, known.a, even), decode(raw.b, known.b, odd)};
    }

    #pragma unroll
    for (unsigned t = 0; t < 8; ++t) {
        const unsigned pos = a + t*M;
        const unsigned x = (even.first + 3*t)&7;
        const unsigned y = (odd.first + 3*t)&7;
        const int h0 = Correct ? lift(packed.a, x) : 0;
        const int h1 = Correct ? lift(packed.b, y) : 0;
        const Split lo = carry(small[t].a, high[t].a, h0, 35 + (x < even.wideCount), 0);
        const Split hi = carry(small[t].b, high[t].b, h1, 35 + (y < odd.wideCount), lo.carry);
        reinterpret_cast<Digits*>(digits)[pos] = {lo.digit, hi.digit};
        outgoing[pos] = hi.carry;
        if constexpr (Correct) {
            fresh.a += foldDigit(lo.digit, x);
            fresh.b += foldDigit(hi.digit, y);
        }
    }
    if constexpr (Correct) next.write(a, {reweight(fresh.a, even), reweight(fresh.b, odd)});
}
#endif
