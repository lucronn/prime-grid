#pragma once

#include "gfn_family_four_sign_tiles.h"
#include <string_view>

namespace sign_linear {
using namespace sign_carry;
using namespace sign_radix4;

// All corrections cross a field boundary, so half-way comparisons use
// the exact field prime. The input must have magnitude less than 3q/2.
inline Lane exact_center(Lane x, Lane q) {
    const Lane half = vshrq_n_s32(q, 1);
    const Lane high = vreinterpretq_s32_u32(vcgtq_s32(x, half));
    const Lane low = vreinterpretq_s32_u32(vcltq_s32(x, vnegq_s32(half)));
    return vmlaq_s32(x, vsubq_s32(high, low), q);
}

inline Twiddle ordinary(int x, U q) {
    return Twiddle::make(x < 0 ? U(int(q)+x) : U(x), q);
}

struct Fixed {
    Twiddle radix;
    std::array<Twiddle, 2> digit;

    // One reduction suffices for the sum of the real product and the
    // predecessor. The wrap has already been applied to prev.
    Lane transfer(Lane lifted, Lane prev, Lane q) const {
        const Rotation c(radix);
        const Lane estimate = vaddq_s32(vqrdmulhq_s32(lifted, c.quotient), vrshrq_n_s32(prev, 30));
        const Lane value = vmlsq_s32(vmlaq_s32(prev, lifted, c.value), estimate, q);
        return exact_center(value, q);
    }

    Lane output(Lane v, Lane h, Lane prev, Lane q, bool triple) const {
        const Rotation a(digit[triple]), c(radix);
        const Lane estimate = vsubq_s32(vqrdmulhq_s32(v, a.quotient), vqrdmulhq_s32(h, c.quotient));
        const Lane value = vmlsq_s32(vmlaq_s32(prev, v, a.value), h, c.value);
        return vmlsq_s32(value, estimate, q);
    }
};

// In the scalar specialization there is no W action between the four
// quarters. Only the immediately preceding column crosses a packet.
struct Chain {
    Machine<true>& m;
    const std::vector<Fold>& folds;
    const Weights weights[2];
    std::array<Fixed, 6> fixed{};

    Chain(Machine<true>& machine, const std::vector<Fold>& tables) :
        m(machine), folds(tables), weights{Weights(m, false), Weights(m, true)} {
        for (int i = 0; i < 6; ++i) {
            const U q = m.mod[i+5].q;
            fixed[i].radix = ordinary(m.real[i+5], q);
            for (int a = 0; a < 2; ++a)
                fixed[i].digit[a] = ordinary(m.multiplier[a].last[i], q);
        }
    }

    template<bool fast>
    void carry(bool triple, bool last, Trace* trace) const {
        const Weights& w = weights[triple];
        Digits delay{};
        Lane prior = vdupq_n_s32(0);
        uint32x4_t maximum = vdupq_n_u32(0);
        for (int pos = -4; pos < m.n; pos += 4) {
            const int col = pos < 0 ? m.n-4 : pos;
            std::array<Lane, 5> k;
            for (int i = 0; i < 5; ++i) {
                const Lane q = vdupq_n_s32(w.fields[i].q);
                const Lane raw = load(m.images[i].data()+col);
                k[i] = fast ? exact_center(raw, q) : symmetric(raw, q);
            }
            Digits row;
            const Lane beta = bytes(m.diagonal.data()+col);
            Lane total = vshlq_n_s32(beta, 18);
            for (int i = 0; i < 6; ++i) {
                const auto& field = w.fields[i+5];
                const Lane q = vdupq_n_s32(field.q);
                const Lane lifted = field.reduce(linear(k, field.bridge));
                const Lane diff = vsubq_s32(load(m.images[i+5].data()+col), lifted);
                const Lane prev = vextq_s32(delay[i], diff, 3);
                delay[i] = diff;
                if constexpr (fast) {
                    row[i] = fixed[i].transfer(lifted, prev, q);
                } else {
                    Dot sum{};
                    term(sum, lifted, field.real);
                    term(sum, prev, field.one);
                    row[i] = symmetric(positive(field.reduce(sum), q), q);
                }
                total = vaddq_s32(total, row[i]);
            }
            const Lane level = vshrq_n_s32(vshlq_n_s32(total, 13), 13);
            ProjectionParts projection{linear(row, w.mult.local.terms.data()), {}};
            term(projection.low, level, w.local.low);
            term(projection.high, level, w.local.high);
            const Lane h = projection.round(m.draws.data()+col);
            maximum = vmaxq_u32(maximum, vshlq_n_u32(vreinterpretq_u32_s32(vabsq_s32(level)), 9));
            maximum = vmaxq_u32(maximum, vreinterpretq_u32_s32(vabsq_s32(h)));
            if (pos < 0) {
                // Only lane three feeds column zero. Lane zero of this
                // seed packet used the dummy delay, and is discarded.
                maximum = vsetq_lane_u32(0, maximum, 0);
                for (Lane& value : delay) value = vnegq_s32(value);
                prior = vnegq_s32(h);
                continue;
            }
            if (trace) record(*trace, col, k, row, level, projection, h, m.u, m.v, m.mod);
            const Lane prev = vextq_s32(prior, h, 3);
            store_bits(m.parity.data()+col, veorq_s32(beta, vandq_s32(prev, vdupq_n_s32(1))));
            prior = h;
            for (int i = 0; i < 11; ++i) {
                const auto& field = w.fields[i];
                const Lane q = vdupq_n_s32(field.q);
                Lane out;
                if constexpr (fast) {
                    if (i < 5) {
                        Dot sum = linear(row, field.emit.weights.data());
                        term(sum, level, field.emit.level);
                        term(sum, h, -field.real);
                        out = vaddq_s32(field.reduce(sum), prev);
                    } else {
                        out = fixed[i-5].output(row[i-5], h, prev, q, triple);
                    }
                    if (last) out = positive(center(out, q), q);
                } else {
                    out = positive(emission<true>(field, i, row, level, h, vdupq_n_s32(0), prev), q);
                }
                store(m.images[i].data()+col, out);
            }
        }
        assert(vmaxvq_u32(maximum) < (1u << 27));
    }

    // All paths share the same untiled transform and precomputed constants.
    void step(bool triple, bool last, int mode, Trace* trace = nullptr) const {
        m.prepare_square();
        for (int i = 0; i < 11; ++i) {
            const auto& plan = m.plan[i];
            auto& data = m.images[i];
            tile_field<false, true>(plan, data, false, i < 5 ? &folds[i] : nullptr, 0);
            if (mode == 2) finish_pair<true, true>(plan, data);
            else finish_pair<true>(plan, data);
        }
        if (mode == 0) sweep(m, weights[triple], trace, emit<true>);
        else if (mode == 1) carry<false>(triple, last, trace);
        else carry<true>(triple, last, trace);
    }

    void run(std::string_view bits, int mode) const {
        assert(mode >= 0 && mode <= 2);
        for (size_t i = 0; i < bits.size(); ++i)
            step(bits[i] == '1', i+1 == bits.size(), mode);
    }
};
} // namespace sign_linear
