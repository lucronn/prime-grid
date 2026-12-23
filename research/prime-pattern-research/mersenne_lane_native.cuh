#pragma once

#include "mersenne_lane_carry.cuh"

// The 10M PRPLL width transform owns eight columns spaced 128 apart.
// A line supplies the radix-five coordinate and the low ten binary bits.
namespace native_lane {
using lane_carry::Digits;
using lane_carry::Limbs;
using lane_carry::Phase;
using lane_carry::i64;
static_assert(EXP == 371326717 && N == 10u << 20);

#if defined(__CUDACC__) || defined(__CUDA__)
#define NATIVE_LANE_INLINE __host__ __device__ __forceinline__
#else
#define NATIVE_LANE_INLINE inline
#endif

NATIVE_LANE_INLINE unsigned address(unsigned lane, unsigned line) {
    return (line % 5)*L + (line % 1024)*128 + lane;
}

struct Phases { Phase even, odd; };

NATIVE_LANE_INLINE Phases phases(unsigned lane, unsigned line) {
    // For the first logical pair j, j = 1024*lane+(line%1024) mod 2^20
    // and j = line mod 5. Recover f = -2*p*j mod N without a wide division:
    // -2*p = 1 mod 5, and the inverse of 2^21 modulo five is three.
    constexpr unsigned binary = N/5;
    const unsigned index = 1024*lane + line%1024;
    const unsigned low = (0u - 2*EXP*index) & (binary-1);
    const unsigned f = low + binary*((3*(line%5 + 5 - low%5))%5);
    constexpr unsigned step = lane_carry::expRemainder;
    return {lane_carry::phase(f), lane_carry::phase(f + (f < step ? N : 0u) - step)};
}

NATIVE_LANE_INLINE unsigned slot(Phase phase, unsigned column) {
    // A column step advances the digit index by 5N/8. Since p = 5 mod 8
    // the corresponding phase moves backwards by one eighth.
    return (phase.first + 8 - column) & 7;
}

NATIVE_LANE_INLINE unsigned canonical31(unsigned x) {
    return x == (1u << 31)-1 ? 0u : x;
}

template<int Scale>
NATIVE_LANE_INLINE void decodePairs(unsigned lane, unsigned line, const Pair (&small)[8],
                                    const Limbs (&large)[8], Pair inverse,
                                    Digits (&digits)[8], i64 (&outgoing)[8]) {
    const Phases p = phases(lane, line);
    Pair residues[8];
    Digits high[8];
    Pair known{};
    #pragma unroll
    for (unsigned i = 0; i < 8; ++i) {
        // crt folds either encoding of M61 zero. The M31 limb must be
        // canonical too, or the unsigned reconstruction of zero can equal Q.
        residues[i] = {canonical31(small[i].a), canonical31(small[i].b)};
        high[i] = {lane_carry::crt<true>(residues[i].a, large[i].a),
                   lane_carry::crt<true>(residues[i].b, large[i].b)};
        known.a += lane_carry::foldCRT(residues[i].a, high[i].a, slot(p.even, i));
        known.b += lane_carry::foldCRT(residues[i].b, high[i].b, slot(p.odd, i));
    }
    const unsigned even = lane_carry::decode(inverse.a, known.a, p.even);
    const unsigned odd = lane_carry::decode(inverse.b, known.b, p.odd);
    #pragma unroll
    for (unsigned i = 0; i < 8; ++i) {
        const unsigned x = slot(p.even, i), y = slot(p.odd, i);
        const auto lo = lane_carry::carry<Scale>(
            residues[i].a, high[i].a, lane_carry::lift(even, x), 35 + (x < p.even.wideCount), 0);
        const auto hi = lane_carry::carry<Scale>(
            residues[i].b, high[i].b, lane_carry::lift(odd, y), 35 + (y < p.odd.wideCount), lo.carry);
        digits[i] = {lo.digit, hi.digit};
        outgoing[i] = hi.carry;
    }
}

NATIVE_LANE_INLINE Pair fold(unsigned lane, unsigned line, const Digits (&digits)[8]) {
    const Phases p = phases(lane, line);
    Pair sum{};
    #pragma unroll
    for (unsigned i = 0; i < 8; ++i) {
        sum.a += lane_carry::foldDigit(digits[i].a, slot(p.even, i));
        sum.b += lane_carry::foldDigit(digits[i].b, slot(p.odd, i));
    }
    return {lane_carry::reweight(sum.a, p.even), lane_carry::reweight(sum.b, p.odd)};
}

NATIVE_LANE_INLINE Pair finish(unsigned lane, unsigned line, Digits (&digits)[8],
                              const i64 (&incoming)[8]) {
    const Phase even = phases(lane, line).even;
    #pragma unroll
    for (unsigned i = 0; i < 8; ++i) {
        // incoming[i] belongs to this pair's logical predecessor, which
        // generally lives in another thread. Leave the spill in the high digit.
        const unsigned bits = 35 + (slot(even, i) < even.wideCount);
        const i64 half = 1ll << (bits-1);
        const i64 biased = digits[i].a + incoming[i] + half;
        digits[i].a = (biased & (2*half-1)) - half;
        digits[i].b += biased >> bits;
    }
    return fold(lane, line, digits);
}

#undef NATIVE_LANE_INLINE
} // namespace native_lane
