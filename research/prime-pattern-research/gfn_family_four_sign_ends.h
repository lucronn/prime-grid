#pragma once

#include "gfn_family_four_sign_linear.h"

namespace sign_ends {
using namespace sign_radix4;
using sign_linear::Chain;
using sign_lanes::Octet;

// The two 4x4 transposes are their own inverses.
inline Quartet transpose(Quartet v) {
    const auto ab = vzipq_s32(v.a, v.b);
    const auto cd = vzipq_s32(v.c, v.d);
    v.a = vcombine_s32(vget_low_s32(ab.val[0]), vget_low_s32(cd.val[0]));
    v.b = vcombine_s32(vget_high_s32(ab.val[0]), vget_high_s32(cd.val[0]));
    v.c = vcombine_s32(vget_low_s32(ab.val[1]), vget_low_s32(cd.val[1]));
    v.d = vcombine_s32(vget_high_s32(ab.val[1]), vget_high_s32(cd.val[1]));
    return v;
}

// With four nonzero projections only the even coefficients are used
// outside their pair sums. The odd quotients can stay uncentered.
inline Octet folded_square(const Octet& x, Rotation root, Lane q, Lane inverse,
                           const Twiddle* factors) {
    Lane high[4];
    for (int i = 0; i < 4; ++i) high[i] = root.times(x[i+4], q);
    sign_lanes::Dot dots[width] = {};
    #pragma clang loop unroll(full)
    for (U i = 0; i < width; ++i) {
        const Lane twice = vaddq_s32(x[i], x[i]);
        #pragma clang loop unroll(full)
        for (U j = i; j < width; ++j) {
            const auto right = i+j >= width ? high[j-4] : x[j];
            dots[(i+j)%width].add(i == j ? x[i] : twice, right);
        }
    }
    Lane even[4], pairs[4], values, slopes;
    for (int i = 0; i < 4; ++i) {
        even[i] = dots[2*i].reduce(q, inverse);
        const Lane odd = dots[2*i+1].quotient(q, inverse);
        pairs[i] = center(vaddq_s32(even[i], odd), q);
        values[i] = int(factors[i].value);
        slopes[i] = int((factors[i].quotient+1u) >> 1);
    }
    const Lane left = center(vaddq_s32(pairs[0], pairs[1]), q);
    const Lane right = center(vaddq_s32(pairs[2], pairs[3]), q);
    Octet k;
    k[0] = center(Rotation(values, slopes).times(vaddq_s32(left, right), q), q);
    k[4] = center(vsubq_s32(k[0], left), q);
    k[2] = center(vsubq_s32(k[0], pairs[0]), q);
    k[6] = center(vsubq_s32(k[4], pairs[2]), q);
    for (int i = 0; i < 4; ++i) k[2*i+1] = center(vsubq_s32(k[2*i], even[i]), q);
    return k;
}

template<bool filtered, bool shortened>
void stitched(const Plan& plan, Words& data, const Fold* fold) {
    const U g = plan.m/4;
    const Lane q = vdupq_n_s32(plan.q), inverse = vdupq_n_s32(2-int(plan.q));
    const auto& roots = plan.normal;
    for (U j = 0; j < g; ++j) {
        U* p = data.data()+4*width*j;
        const U node = g+j, mirror = 2*g-1-j;
        const Rotation top(roots[node]), left(roots[2*node]), right(roots[2*node+1]);
        Quartet a(p, width), b(p+4, width);
        a.forward<false>(q, top, top, left, right);
        b.forward<false>(q, top, top, left, right);
        a = transpose(a);
        b = transpose(b);
        Octet x = {a.a, a.b, a.c, a.d, b.a, b.b, b.c, b.d};
        for (Lane& word : x) word = center(word, q);
        const Twiddle* pair = filtered ? fold->wrap.data()+2*j : roots.data()+2*node;
        const auto wrap = sign_lanes::siblings(pair[0], pair[1]);
        if constexpr (shortened) {
            x = folded_square(x, wrap, q, inverse, fold->correction.data()+4*j);
        } else {
            x = sign_lanes::square(x, wrap, q, inverse);
            if constexpr (filtered) sign_lanes::filter(x, fold->correction.data()+4*j, q);
        }
        a.a = x[0]; a.b = x[1]; a.c = x[2]; a.d = x[3];
        b.a = x[4]; b.b = x[5]; b.c = x[6]; b.d = x[7];
        a = transpose(a);
        b = transpose(b);
        const Rotation parent(roots[mirror]), lo(roots[2*mirror+1]), hi(roots[2*mirror]);
        a.inverse<false>(q, parent, parent, lo, hi);
        b.inverse<false>(q, parent, parent, lo, hi);
        a.write(p, width);
        b.write(p+4, width);
    }
}

inline bool nonzero(const Fold& fold, U m) {
    // In each quarter the correction is identically zero or t/(t-delta^8).
    for (U j = 0; j < 4; ++j)
        if (!fold.correction[j*(m/4)].value) return false;
    return true;
}

inline bool supported(const Plan& plan, const Fold* fold) {
    // An odd number of layers ends in a single binary split.
    const bool paired = __builtin_ctz(plan.m)%2 == 0;
    return plan.m >= 16 && paired && (!fold || plan.m/4 >= fold->stop);
}

inline void field(const Plan& plan, Words& data, const Fold* fold, int mode) {
    assert(mode >= 1 && mode <= 3);
    if (!supported(plan, fold)) {
        tile_field<false, true>(plan, data, false, fold, 0);
        finish_pair<true, true>(plan, data);
        return;
    }
    const U g = plan.m/4;
    for (U groups = 1; groups < g; groups *= 4) split_pair<false>(plan, data, groups, fold);
    if (mode == 1) {
        for (U j = 0; j < g; j += 128) {
            const U stop = std::min(g, j+128);
            split_pair<false>(plan, data, g, fold, j, stop);
            if (fold) sign_lanes::terminal<true>(plan, data, fold, 4*j, 4*stop);
            else sign_lanes::terminal<false>(plan, data, nullptr, 4*j, 4*stop);
            join_pair<false>(plan, data, g, false, fold, j, stop);
        }
    } else if (!fold) {
        stitched<false, false>(plan, data, nullptr);
    } else if (mode == 3 && nonzero(*fold, plan.m)) {
        stitched<true, true>(plan, data, fold);
    } else {
        stitched<true, false>(plan, data, fold);
    }
    for (U groups = g/4; groups > 1; groups /= 4)
        join_pair<false>(plan, data, groups, false, fold);
    finish_pair<true, true>(plan, data);
}

inline void step(const Chain& chain, bool triple, bool last, int mode, Trace* trace = nullptr) {
    if (mode == 0) return chain.step(triple, last, 2, trace);
    auto& machine = chain.m;
    machine.prepare_square();
    for (int i = 0; i < 11; ++i) {
        const Fold* fold = i < 5 ? &chain.folds[i] : nullptr;
        field(machine.plan[i], machine.images[i], fold, mode);
    }
    chain.carry<true>(triple, last, trace);
}

inline void run(const Chain& chain, std::string_view bits, int mode) {
    if (mode == 0) return chain.run(bits, 2);
    for (size_t i = 0; i < bits.size(); ++i)
        step(chain, bits[i] == '1', i+1 == bits.size(), mode);
}
} // namespace sign_ends
