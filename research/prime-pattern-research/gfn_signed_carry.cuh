#pragma once

#include <stdint.h>

namespace gfn_signed_carry {
// Internal steps only. The Shoup forward column accepts digits in [0,4q).
// The regular carry materializes a canonical image at every sample point.
template<uint32_t q, int Shift = 53>
__device__ __forceinline__ uint32_t encode(int64_t low, int32_t high) {
    static_assert(q > (1u << 29) && q < (1u << 30));
    static_assert(Shift == 53 || Shift == 48);
    constexpr int32_t rem = (uint64_t(1) << Shift) % q;
    constexpr int32_t centered = rem > int32_t(q/2) ? rem-int32_t(q) : rem;
    constexpr int32_t reciprocal = (uint64_t(1) << 60) / q;
    const int64_t z = low + int64_t(high)*centered;
    const int32_t quotient = __mulhi(int32_t(z >> 28), reciprocal);
    // Signed high multiplication rounds down. The positive lift fits in
    // one word, even when the provisional quotient is one too high.
    return uint32_t(z) + q - uint32_t(quotient)*q;
}
} // namespace gfn_signed_carry
