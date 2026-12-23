#pragma once

#include <stdint.h>

#if defined(__CUDACC__) || defined(__CUDA__)
#define GFN_SCALED_INLINE __host__ __device__ __forceinline__
#else
#define GFN_SCALED_INLINE inline
#endif

namespace gfn_scaled_digit {

// A square of digits scaled by 1/R is scaled by 1/R^2, R = 2^32.
// Undo both factors in the original CRT weight, with two bounded shifts.
template<uint32_t q, uint32_t old_scale>
GFN_SCALED_INLINE constexpr uint32_t scale() {
    static_assert(old_scale > 0 && old_scale < q);
    constexpr uint64_t once = (uint64_t(old_scale) << 32) % q;
    return uint32_t((once << 32) % q);
}

// After recentering and adding the two incoming corrections, x = low + 2^Shift*high.
// Pass the signed parts before moving the carry out of low. Keep the shift-48
// high sum wide until recentering. The caller saves parity directly from low.
template<uint32_t q, int Shift>
GFN_SCALED_INLINE uint32_t encode(int64_t low, int32_t high) {
    static_assert(Shift == 48 || Shift == 53);
    static_assert(q > (1u << 24) && q < (1u << 30) && (q-1) % (1u << 16) == 0);
    constexpr int32_t r = int32_t((uint64_t(1) << Shift) % q);
    constexpr int32_t centered = r > int32_t(q/2) ? r-int32_t(q) : r;
    // |low| < 2^54 and |centered| < q/2 give |z| < qR/2 for every int32 high.
    const int64_t z = low + int64_t(high)*centered;
    // q^{-1} = 2-q mod R. Interpret m as a signed word, so |m*q| <= qR/2.
    const uint32_t bits = uint32_t(z)*(2u-q);
#if defined(__CUDA_ARCH__)
    const int32_t top = __mulhi(int32_t(bits), int32_t(q));
#else
    const int64_t m = int64_t(bits ^ 0x80000000u) - (int64_t(1) << 31);
    const int32_t top = int32_t((m*q) >> 32);
#endif
    // The low words cancel exactly. q+(z-m*q)/R lies strictly between 0 and
    // 2q and represents x/R, so the first forward butterfly can omit reduce(a).
    return uint32_t(z >> 32) + q - uint32_t(top);
}

} // namespace gfn_scaled_digit

#undef GFN_SCALED_INLINE
