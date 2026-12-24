#pragma once

#include "gfn_dither_ntt.h"
#include <array>
#include <cassert>
#include <vector>

namespace sign_inverse {
using namespace dither_ntt::detail;
using Word = uint32_t;
using Words = std::vector<Word>;
constexpr Word width = 8;
constexpr Word target = 1 << 21;
enum Method { plain, immediate, deferred };

struct Plan {
    Word q, m, root;
    std::vector<Twiddle> normal, scaled;
    std::array<Twiddle, 4> factor;
    Twiddle normalization;

    Plan(Word q, Word n, int sign, int k) :
        q(q), m(n/width), root(root_of_order(2*m, q)), normal(m), scaled(m-4),
        normalization(Twiddle::make(q-(q-1)/m, q)) {
        assert(m >= 8 && !(m & (m-1)) && !(n % width) && (q-1) % (2*m) == 0);
        assert((sign == 1 || sign == -1) && (k == 1 || k == 2));
        const Word z = power(root, m/4, q);
        const Word radical = subtract(z, power(z, 3, q), q);
        assert(power(radical, 2, q) == 2);
        for (Word block = 0; block < 4; ++block) {
            const int orientation = block == 0 || block == 3 ? 1 : -1;
            const Word s = orientation == sign ? radical : q-radical;
            factor[block] = Twiddle::make(power(s-1, k, q), q);
        }
        normal[0] = Twiddle::make(1, q);
        for (Word groups = 1; groups < m; groups *= 2) {
            const Twiddle advance = Twiddle::make(power(root, m/(2*groups), q), q);
            for (Word j = 0; j < groups; ++j)
                normal[groups+j] = Twiddle::make(advance.multiply(normal[j].value, q), q);
        }
        for (Word groups = 4; groups < m; groups *= 2) {
            for (Word j = 0; j < groups; ++j) {
                const auto mirror = normal[2*groups-1-j];
                const auto scale = factor[4*j/groups];
                scaled[groups-4+j] = Twiddle::make(scale.multiply(mirror.value, q), q);
            }
        }
    }
};

inline void butterfly(Word *p, Word half, Word begin, Word end, Twiddle mirror, Word q) {
    for (Word i = begin; i < end; ++i) {
        const Word a = p[i], b = p[i+half];
        p[i] = add(a, b, q);
        p[i+half] = mirror.multiply(subtract(b, a, q), q);
    }
}

template<Method method>
Word inverse(const Plan& plan, Words& data) {
    const Word m = plan.m, q = plan.q;
    Word extra = 0;
    // All three arms use the same first stage. Hoist each of the four
    // scaling constants over its contiguous run of terminal pairs.
    for (Word block = 0; block < 4; ++block) {
        const auto scale = plan.factor[block];
        for (Word j = block*(m/8); j < (block+1)*(m/8); ++j) {
            Word *p = data.data()+2*width*j;
            const auto mirror = method == plain ? plan.normal[m-1-j] : plan.scaled[m/2-4+j];
            for (Word i = 0; i < width; ++i) {
                const Word a = p[i], b = p[i+width];
                const Word sum = add(a, b, q);
                if (method == immediate || (method == deferred && m == 8)) {
                    p[i] = scale.multiply(sum, q);
                    ++extra;
                } else {
                    p[i] = sum;
                }
                p[i+width] = mirror.multiply(subtract(b, a, q), q);
            }
        }
    }
    for (Word groups = m/4; groups; groups /= 2) {
        const Word half = width*m/(2*groups);
        for (Word j = 0; j < groups; ++j) {
            Word *p = data.data()+2*half*j;
            Word begin = 0;
            if (method == deferred && groups >= 4) {
                // Only the first degree-eight child still needs its factor.
                butterfly(p, half, 0, width, plan.scaled[groups-4+j], q);
                begin = width;
                if (groups == 4) {
                    const auto scale = plan.factor[j];
                    for (Word i = 0; i < width; ++i) p[i] = scale.multiply(p[i], q);
                    extra += width;
                }
            }
            butterfly(p, half, begin, half, plan.normal[2*groups-1-j], q);
        }
    }
    for (auto& value : data) value = plan.normalization.multiply(value, q);
    return extra;
}

inline Word apply(Method method, const Plan& plan, Words& data) {
    if (method == plain) return inverse<plain>(plan, data);
    if (method == immediate) return inverse<immediate>(plan, data);
    assert(method == deferred);
    return inverse<deferred>(plan, data);
}

} // namespace sign_inverse
