#pragma once
#include <assert.h>
#include <stdint.h>
#ifdef __CUDACC__
#include <cuda_runtime.h>
#define GRID_PHI10_INLINE __host__ __device__ __forceinline__
#else
#define GRID_PHI10_INLINE inline
#endif

namespace grid_phi10_carry {

// Digit value is lo + 2^64 hi, with unsigned lo even for negative digits.
struct Digit {
    uint64_t lo;
    int32_t hi;
};

struct Parts {
    Digit first, second;
    int32_t third;
};

struct Wide {
    uint64_t lo, mid, hi;
};

struct Params {
    Digit radix;
    Wide square, bias;
    uint64_t square_reciprocal;
    Digit radix_reciprocal;
};

// Host setup once per even radix B in [912987^4, 920000^4].
inline Params make_params(uint64_t radix_lo, uint32_t radix_hi) {
    using U128 = unsigned __int128;
    const U128 radix = (U128(radix_hi) << 64) | radix_lo;
    assert((radix_lo & 1) == 0);
    assert(radix >= U128(912987)*912987*912987*912987);
    assert(radix <= U128(920000)*920000*920000*920000);

    const U128 low = U128(radix_lo)*radix_lo;
    const U128 upper = (low >> 64) + 2*U128(radix_lo)*radix_hi
                     + (U128(radix_hi)*radix_hi << 64);
    const Wide square{uint64_t(low), uint64_t(upper), uint64_t(upper >> 64)};

    // C = 2^23 B^2 + (B^2+B)/2. Form (2^24+1)(B^2/2) + B/2.
    constexpr uint64_t scale = (1u << 24) + 1;
    const uint64_t half_lo = (square.lo >> 1) | (square.mid << 63);
    const U128 bias_lo = U128(half_lo)*scale + uint64_t(radix >> 1);
    const U128 bias_upper = (upper >> 1)*scale + (radix >> 65) + (bias_lo >> 64);
    const Wide bias{uint64_t(bias_lo), uint64_t(bias_upper), uint64_t(bias_upper >> 64)};

    constexpr U128 power = U128(1) << 127;
    const bool round_up = (square.mid & ((1u << 31)-1)) != 0 || square.lo != 0;
    const uint64_t divisor = uint64_t(upper >> 31) + round_up; // ceil(B^2 / 2^95)
    const uint64_t square_reciprocal = uint64_t(power / divisor);
    const U128 reciprocal = ((power / radix) << 34) + (((power % radix) << 34) / radix);
    return {{radix_lo, int32_t(radix_hi)}, square, bias, square_reciprocal,
            {uint64_t(reciprocal), int32_t(reciprocal >> 64)}};
}

GRID_PHI10_INLINE uint64_t mulhi(uint64_t a, uint64_t b) {
#ifdef __CUDA_ARCH__
    return __umul64hi(a, b);
#else
    return uint64_t((static_cast<unsigned __int128>(a)*b) >> 64);
#endif
}

GRID_PHI10_INLINE Digit centered(uint64_t lo, uint64_t hi, Digit radix) {
    const uint64_t half_lo = (radix.lo >> 1) | (uint64_t(radix.hi) << 63);
    return {lo - half_lo, int32_t(hi) - (radix.hi >> 1) - (lo < half_lo)};
}

// c = lo + 2^64 mid + 2^128 hi, |c| <= packed.bound(B, 2^20).
// X = multiplier*c+C = (third+2^23) B^2 + (second+B/2) B + (first+B/2).
// 11*bound/B^2 < 8304722, hence 0 < X < 2^24 B^2 < 2^183.
template<unsigned multiplier>
GRID_PHI10_INLINE Parts split(uint64_t lo, uint64_t mid, int64_t hi, const Params& p) {
    static_assert(multiplier == 1 || multiplier == 11);
    // Unsigned operations compute the biased result modulo 2^192.
    const uint64_t prod_lo = lo*multiplier;
    const uint64_t x0 = prod_lo + p.bias.lo;
    const uint64_t carry = mulhi(lo, multiplier) + (x0 < prod_lo);
    const uint64_t prod_mid = mid*multiplier;
    const uint64_t sum_mid = prod_mid + p.bias.mid;
    const uint64_t x1 = sum_mid + carry;
    const uint64_t x2 = uint64_t(hi)*multiplier + p.bias.hi + mulhi(mid, multiplier)
                      + (sum_mid < prod_mid) + (x1 < sum_mid);

    // D=B^2 in (2^158,2^159). Approximate X/D by
    // floor(X/2^128) * floor(2^127/ceil(D/2^95)) / 2^94.
    // The three downward errors are < 2^-30, 2^-39 and 2^-39, respectively.
    // Leave any missing unit in T = X - high*D, so 0 <= T < 2D.
    uint64_t high = mulhi(x2, p.square_reciprocal) >> 30;
    const uint64_t t0 = x0 - p.square.lo*high;
    const uint64_t borrow = mulhi(p.square.lo, high) + (t0 > x0);
    const uint64_t diff_mid = x1 - p.square.mid*high;
    const uint64_t t1 = diff_mid - borrow;
    const uint64_t t2 = x2 - p.square.hi*high - mulhi(p.square.mid, high)
                      - (diff_mid > x1) - (diff_mid < borrow);

    // q = floor(floor(T/2^78)*floor(2^161/B)/2^83). The underestimate
    // before the outer floor is < 2^78/B + T/2^161 < 1. The bottom
    // 64 product bits are discarded, and the top limb fits in 36 bits.
    const uint64_t n0 = (t1 >> 14) | (t2 << 50);
    const uint64_t n1 = t2 >> 14;
    const uint64_t r0 = p.radix_reciprocal.lo;
    const uint64_t r1 = uint64_t(p.radix_reciprocal.hi);
    const uint64_t middle = mulhi(n0, r0);
    const uint64_t partial = middle + n0*r1;
    const uint64_t product_mid = partial + n1*r0;
    const uint64_t product_hi = n1*r1 + mulhi(n0, r1) + mulhi(n1, r0)
                              + (partial < middle) + (product_mid < partial);
    uint64_t q0 = (product_mid >> 19) | (product_hi << 45);
    uint64_t q1 = product_hi >> 19;

    // u = T - qB is below 2B, so only its bottom two limbs are needed.
    const uint64_t b0 = p.radix.lo;
    const uint64_t b1 = uint64_t(p.radix.hi);
    uint64_t u0 = t0 - q0*b0;
    uint64_t u1 = t1 - mulhi(q0, b0) - q1*b0 - q0*b1 - (u0 > t0);
    if (u1 > b1 || (u1 == b1 && u0 >= b0)) {
        u1 -= b1 + (u0 < b0);
        u0 -= b0;
        ++q0;
        q1 += (q0 == 0);
    }
    // Now q = floor(T/B). Repair the first estimate if T >= D.
    if (q1 > b1 || (q1 == b1 && q0 >= b0)) {
        q1 -= b1 + (q0 < b0);
        q0 -= b0;
        ++high;
    }
    return {centered(u0, u1, p.radix), centered(q0, q1, p.radix),
            int32_t(high) - (1 << 23)};
}

} // namespace grid_phi10_carry

#undef GRID_PHI10_INLINE
