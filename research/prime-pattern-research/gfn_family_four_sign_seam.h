#pragma once

#include "gfn_family_four_sign_tiles.h"
#include <string_view>

namespace sign_seam {
using namespace sign_radix4;
using namespace sign_carry;

// Fold the fixed weights 1, alpha, theta, alpha*theta into each emission.
// These are the roots normal[0], normal[2], normal[1], normal[3].
struct Opening {
    std::array<std::array<Coefficients, 4>, 11> output{};

    template<bool scalar>
    Opening(const Stream<scalar>& m, const Weights& weights) {
        for (int s = 0; s < 11; ++s) {
            const auto& src = weights.fields[s];
            const auto& roots = m.plan[s].normal;
            assert(roots[2].multiply(roots[1].value, src.q) == roots[3].value);
            for (int r = 0; r < 4; ++r) {
                auto& dst = output[s][r];
                const int root = roots[(r%2)*2+r/2].value;
                auto rotate = [&](int value) {
                    const int t = int(int64_t(value)*root % src.q);
                    if (t > src.q/2) return t-src.q;
                    if (t < -src.q/2) return t+src.q;
                    return t;
                };
                dst.q = src.q;
                dst.one = rotate(src.one);
                dst.real = rotate(src.real);
                dst.radical = rotate(src.radical);
                dst.emit.level = rotate(src.emit.level);
                for (int i = 0; i < 6; ++i) dst.emit.weights[i] = rotate(src.emit.weights[i]);
            }
        }
    }

    template<bool scalar>
    void operator()(Stream<scalar>& m, const Weights&, int col, const Columns& row,
                    const Quarters& beta, const Quarters& level, const Quarters& h,
                    const Quarters& prior) const {
        const auto wh = root_times(h);
        Quarters prev;
        for (int r = 0; r < 4; ++r) {
            prev[r] = vextq_s32(prior[r], h[r], 3);
            const Lane parity = veorq_s32(beta[r], vandq_s32(prev[r], vdupq_n_s32(1)));
            store_bits(m.parity.data()+col+r*m.j, parity);
        }
        for (int s = 0; s < 11; ++s) {
            Quarters x;
            for (int r = 0; r < 4; ++r)
                x[r] = emission<scalar>(output[s][r], s, row[r], level[r], h[r], wh[r], prev[r]);
            const Lane q = vdupq_n_s32(output[s][0].q);
            const Rotation theta(m.plan[s].normal[1]);
            const Lane ac = center(vaddq_s32(x[0], x[2]), q);
            const Lane bd = center(vaddq_s32(x[1], x[3]), q);
            const Lane diff = center(vsubq_s32(x[0], x[2]), q);
            const Lane turn = theta.times(vsubq_s32(x[1], x[3]), q);
            U* dest = m.images[s].data()+col;
            store(dest, vaddq_s32(ac, bd));
            store(dest+m.j, vsubq_s32(ac, bd));
            store(dest+2*m.j, vaddq_s32(diff, turn));
            store(dest+3*m.j, vsubq_s32(diff, turn));
        }
    }
};

// The representation is conventional on entry and exit. Only consecutive
// primary steps inside a run can consume the preweighted four-quarter form.
template<bool scalar>
struct Chain {
    Machine<scalar>& m;
    const std::vector<Fold>& folds;
    const Weights weights[2];
    const Opening opening[2];

    Chain(Machine<scalar>& machine, const std::vector<Fold>& tables) :
        m(machine), folds(tables), weights{Weights(m, false), Weights(m, true)},
        opening{Opening(m, weights[0]), Opening(m, weights[1])} {}

    template<bool entered>
    void step(bool triple, bool keep_open, U tile_words, Trace* trace = nullptr) const {
        m.prepare_square();
        const bool weighted = !scalar && m.label.k != 0;
        for (int s = 0; s < 11; ++s)
            tile_field<entered, false>(m.plan[s], m.images[s], weighted, s < 5 ? &folds[s] : nullptr, tile_words);
        if (keep_open) sweep(m, weights[triple], trace, opening[triple]);
        else sweep(m, weights[triple], trace, emit<scalar>);
    }

    void run(std::string_view bits, bool merge, U tile_words) const {
        for (size_t pos = 0; pos < bits.size(); ++pos) {
            const bool triple = bits[pos] == '1';
            const bool next = merge && pos+1 < bits.size();
            if (merge && pos) step<true>(triple, next, tile_words);
            else if (!merge && !tile_words) paired_square<scalar, true, true>(m, folds, triple);
            else step<false>(triple, next, tile_words);
        }
    }
};
} // namespace sign_seam
