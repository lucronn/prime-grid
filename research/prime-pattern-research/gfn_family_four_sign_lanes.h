#pragma once

#include "gfn_family_four_sign_fused.h"

namespace sign_lanes {
using namespace sign_fused;
using Octet = std::array<Lane, width>;

// Each lane carries one of four consecutive octets. LD4 interleaves the
// first and second halves of two octets. Unzip across the two loads.
inline Octet inputs(const U* p, Lane q) {
    const auto a = vld4q_u32(p);
    const auto b = vld4q_u32(p+16);
    Octet x;
    for (int i = 0; i < 4; ++i) {
        x[i] = center(vreinterpretq_s32_u32(vuzp1q_u32(a.val[i], b.val[i])), q);
        x[i+4] = center(vreinterpretq_s32_u32(vuzp2q_u32(a.val[i], b.val[i])), q);
    }
    return x;
}

inline void outputs(U* p, const Octet& x) {
    uint32x4x4_t a, b;
    for (int i = 0; i < 4; ++i) {
        a.val[i] = vreinterpretq_u32_s32(vzip1q_s32(x[i], x[i+4]));
        b.val[i] = vreinterpretq_u32_s32(vzip2q_s32(x[i], x[i+4]));
    }
    vst4q_u32(p, a);
    vst4q_u32(p+16, b);
}

inline Rotation siblings(Twiddle a, Twiddle b) {
    const int x = int(a.value), y = int(b.value);
    const int h = int((a.quotient+1u) >> 1), k = int((b.quotient+1u) >> 1);
    return Rotation(Lane{x, -x, y, -y}, Lane{h, -h, k, -k});
}

struct Dot {
    int64x2_t left, right;

    void add(Lane a, Lane b) {
        left = vmlal_s32(left, vget_low_s32(a), vget_low_s32(b));
        right = vmlal_high_s32(right, a, b);
    }

    Dot operator+(const Dot& other) const {
        return {vaddq_s64(left, other.left), vaddq_s64(right, other.right)};
    }

    Dot operator-(const Dot& other) const {
        return {vsubq_s64(left, other.left), vsubq_s64(right, other.right)};
    }

    Lane quotient(Lane q, Lane inverse) const {
        // q(2-q) = 1 mod 2^32. Cancel the low words, then take the signed
        // high words. The same factor of 2^-32 applies to every output.
        const Lane low = vuzp1q_s32(vreinterpretq_s32_s64(left), vreinterpretq_s32_s64(right));
        const Lane m = vmulq_s32(low, inverse);
        const auto a = vmlsl_s32(left, vget_low_s32(m), vget_low_s32(q));
        const auto b = vmlsl_high_s32(right, m, q);
        return vuzp2q_s32(vreinterpretq_s32_s64(a), vreinterpretq_s32_s64(b));
    }

    Lane reduce(Lane q, Lane inverse) const {
        return center(quotient(q, inverse), q);
    }
};

inline Octet square(const Octet& x, Rotation root, Lane q, Lane inverse) {
    Lane high[4];
    for (int i = 0; i < 4; ++i) high[i] = root.times(x[i+4], q);
    Dot dots[width] = {};
    #pragma clang loop unroll(full)
    for (U i = 0; i < width; ++i) {
        const Lane twice = vaddq_s32(x[i], x[i]);
        #pragma clang loop unroll(full)
        for (U j = i; j < width; ++j) {
            const Lane right = i+j >= width ? high[j-4] : x[j];
            dots[(i+j)%width].add(i == j ? x[i] : twice, right);
        }
    }
    Octet result;
    for (U i = 0; i < width; ++i) result[i] = dots[i].reduce(q, inverse);
    return result;
}

inline void filter(Octet& c, const Twiddle* factors, Lane q) {
    Lane values, slopes;
    for (int i = 0; i < 4; ++i) {
        values[i] = int(factors[i].value);
        slopes[i] = int((factors[i].quotient+1u) >> 1);
    }

    // Summing in a tree also supplies the prefixes for k_4, k_2 and k_6.
    Lane pairs[4];
    for (int i = 0; i < 4; ++i) pairs[i] = center(vaddq_s32(c[2*i], c[2*i+1]), q);
    const Lane left = center(vaddq_s32(pairs[0], pairs[1]), q);
    const Lane right = center(vaddq_s32(pairs[2], pairs[3]), q);
    Octet k;
    k[0] = center(Rotation(values, slopes).times(vaddq_s32(left, right), q), q);
    k[4] = center(vsubq_s32(k[0], left), q);
    k[2] = center(vsubq_s32(k[0], pairs[0]), q);
    k[6] = center(vsubq_s32(k[4], pairs[2]), q);
    for (int i = 0; i < 8; i += 2) k[i+1] = center(vsubq_s32(k[i], c[i]), q);
    // A zero projection bypasses the filter, possibly in just two lanes.
    const auto skip = vceqzq_s32(values);
    for (U i = 0; i < width; ++i) c[i] = vbslq_s32(skip, c[i], k[i]);
}

template<bool folded>
void terminal(const Plan& plan, Words& data, const Fold* fold, U begin, U end) {
    assert(plan.q >= 1050000000u && plan.q < 1104000000u);
    assert(plan.q*(2u-plan.q) == 1u);
    assert(begin <= end && end <= plan.m && begin%4 == 0 && end%4 == 0);
    const Lane q = vdupq_n_s32(plan.q);
    const Lane inverse = vdupq_n_s32(2-int(plan.q));
    const auto* wraps = folded ? fold->wrap.data() : plan.normal.data()+plan.m/2;
    for (U t = begin; t < end; t += 4) {
        U* p = data.data()+width*t;
        const auto root = siblings(wraps[t/2], wraps[t/2+1]);
        auto c = square(inputs(p, q), root, q, inverse);
        if constexpr (folded) filter(c, fold->correction.data()+t, q);
        outputs(p, c);
    }
}

template<bool folded>
void terminal(const Plan& plan, Words& data, const Fold* fold) {
    terminal<folded>(plan, data, fold, 0, plan.m);
}

} // namespace sign_lanes
