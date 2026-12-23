#pragma once

#include <stdint.h>

namespace gfn_fast {

// Canonical residue of lo + 2^32 mid + 2^64 hi, for -65536 <= hi < 65536.
// Split at bit 53 to match the lazy carry's two existing digit components.
template<uint32_t q>
__device__ __forceinline__ uint32_t residue(uint32_t lo, uint32_t mid, int32_t hi) {
    static_assert(q >= (3u << 28) && q < (1u << 30) && (q & 1u));
    constexpr uint32_t r = (uint64_t(1) << 32) % q;
    constexpr uint32_t s = (uint64_t(1) << 53) % q;
    constexpr uint32_t correction = q - (uint64_t(s) << 27) % q;
    constexpr uint32_t reciprocal = (uint64_t(1) << 61) / q;
    const uint32_t middle = mid & ((1u << 21)-1);
    const uint32_t top = (uint32_t(hi + 65536) << 11) | (mid >> 21);
    const uint64_t z = (uint64_t(middle)*r + lo) + (uint64_t(top)*s + correction);

    // z < 2^59. Dropping 29 low bits and truncating the reciprocal
    // costs less than 2/3 + 1/4 of a quotient unit.
    const uint32_t estimate = __umulhi(uint32_t(z >> 29), reciprocal);
    const uint32_t value = uint32_t(z) - estimate*q;
    return value < q ? value : value-q;
}
}  // namespace gfn_fast
