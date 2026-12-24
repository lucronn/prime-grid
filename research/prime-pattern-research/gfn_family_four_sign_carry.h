#pragma once

#include "gfn_family_four_sign_lanes.h"
#include <cstring>

namespace sign_carry {
using namespace sign_vector;
using sign_lanes::Dot;

// The lane is a column within a quarter. W operates on whole vectors.
using Quarters = std::array<Lane, 4>;
using Digits = std::array<Lane, 6>;
using Columns = std::array<Digits, 4>;
using Lifted = std::array<std::array<Lane, 5>, 4>;

inline Lane bytes(const uint8_t* data) {
    U word;
    std::memcpy(&word, data, sizeof(word));
    const auto half = vmovl_u8(vcreate_u8(word));
    return vreinterpretq_s32_u32(vmovl_u16(vget_low_u16(half)));
}

inline void store_bits(uint8_t* data, Lane values) {
    const auto half = vmovn_u32(vreinterpretq_u32_s32(values));
    const auto packed = vmovn_u16(vcombine_u16(half, half));
    const U word = vget_lane_u32(vreinterpret_u32_u8(packed), 0);
    std::memcpy(data, &word, sizeof(word));
}

// For an input in [0,q), return the unique signed representative.
inline Lane symmetric(Lane value, Lane q) {
    const auto large = vcgtq_s32(value, vshrq_n_s32(q, 1));
    return vsubq_s32(value, vandq_s32(q, vreinterpretq_s32_u32(large)));
}

struct Coefficients {
    int q, one, real, radical;
    int bridge[5];
    Emit emit;

    int scaled(int x) const {
        const U v = (uint64_t(x+q) << 32) % q;
        return int(v) > q/2 ? int(v)-q : int(v);
    }

    Lane reduce(const Dot& sum) const {
        return sum.quotient(vdupq_n_s32(q), vdupq_n_s32(2-q));
    }
};

struct Head {
    int low, high;
    explicit Head(I value) {
        low = int32_t(uint32_t(value));
        const I upper = (value-I(low)) >> 32;
        assert(upper > INT32_MIN && upper <= INT32_MAX);
        high = int(upper);
    }
};

struct Weights {
    std::array<Coefficients, 11> fields{};
    const Multiplier& mult;
    Head local, side;

    template<bool scalar>
    Weights(const Stream<scalar>& m, bool triple) :
        mult(m.multiplier[triple]), local(mult.local.head), side(mult.shifted.head) {
        // Include both shifted rows and every possible draw in the low sum.
        Wide bound = Wide(1) << precision;
        bound += level_scale*(std::abs(I(local.low))+2*std::abs(I(side.low)));
        for (int s = 0; s < 11; ++s) {
            auto& c = fields[s];
            c.q = int(m.mod[s].q);
            c.one = c.scaled(1);
            c.real = c.scaled(m.real[s]);
            c.radical = c.scaled(m.radical[s]);
            if (s < 5) {
                const auto& src = mult.first[s];
                c.emit.level = c.scaled(src.level);
                for (int i = 0; i < 6; ++i) c.emit.weights[i] = c.scaled(src.weights[i]);
            } else {
                const int t = s-5;
                for (int i = 0; i < 5; ++i) c.bridge[i] = c.scaled(m.bridge[t].weights[i]);
                c.emit.weights[t] = c.scaled(mult.last[t]);
                const I magnitude = std::abs(I(mult.local.terms[t]))+2*std::abs(I(mult.shifted.terms[t]));
                bound += Wide(c.q/2)*magnitude;
            }
        }
        assert(bound < (Wide(1) << 63));
        // Bound the two high products and the carry even on the discarded seed lane.
        const I high = level_scale*(std::abs(I(local.high))+2*std::abs(I(side.high)));
        assert(high+(I(1) << 31) < (I(1) << 51));
    }
};

inline void term(Dot& sum, Lane x, int factor) {
    sum.add(x, vdupq_n_s32(factor));
}

template<size_t n>
inline Dot linear(const std::array<Lane, n>& data, const int* weights) {
    Dot sum{};
    #pragma clang loop unroll(full)
    for (size_t i = 0; i < n; ++i) term(sum, data[i], weights[i]);
    return sum;
}

template<bool scalar>
void transfer(const Stream<scalar>& m, const Weights& weights, int col, const Lifted& k,
              Columns& delay, Columns& row) {
    for (int t = 0; t < 6; ++t) {
        const auto& c = weights.fields[5+t];
        const Lane q = vdupq_n_s32(c.q);
        Quarters lifted;
        for (int r = 0; r < 4; ++r)
            lifted[r] = c.reduce(linear(k[r], c.bridge));
        const auto w = root_times(lifted);
        for (int r = 0; r < 4; ++r) {
            const Lane raw = load(m.images[5+t].data()+col+r*m.j);
            const Lane difference = vsubq_s32(raw, lifted[r]);
            const Lane prev = vextq_s32(delay[r][t], difference, 3);
            delay[r][t] = difference;
            Dot sum{};
            term(sum, lifted[r], c.real);
            if constexpr (!scalar) term(sum, w[r], c.radical);
            term(sum, prev, c.one);
            row[r][t] = symmetric(positive(c.reduce(sum), q), q);
        }
    }
}

struct ProjectionParts {
    Dot low, high;

    // The low 32 bits discarded here are below the midpoint's resolution.
    // Combine the signed low accumulators before taking their high words.
    Lane round(const uint16_t* draws) const {
        static_assert(precision == 52);
        const Lane offset = vreinterpretq_s32_u32(vmovl_u16(vld1_u16(draws)));
        const Lane midpoint = vaddq_s32(vshlq_n_s32(offset, 4), vdupq_n_s32(8));
        const Lane head = vuzp2q_s32(vreinterpretq_s32_s64(low.left), vreinterpretq_s32_s64(low.right));
        const Lane carry = vaddq_s32(head, midpoint);
        const auto a = vaddw_s32(high.left, vget_low_s32(carry));
        const auto b = vaddw_high_s32(high.right, carry);
        return vcombine_s32(vshrn_n_s64(a, 20), vshrn_n_s64(b, 20));
    }
};

inline void record(Trace& trace, int offset, const std::array<Lane, 5>& k,
                   const Digits& digits, Lane level, const ProjectionParts& parts, Lane h,
                   const Z& u, const Z& v, const std::vector<Field>& mod) {
    for (int i = 0; i < 4; ++i) {
        const int index = offset+i;
        trace.k[index] = 0;
        for (int t = 0; t < 5; ++t) trace.k[index] += 2*Z(k[t][i])*(u/mod[t].q);
        Z x = level[i]*v;
        for (int t = 0; t < 6; ++t) x -= digits[t][i]*(v/mod[t+5].q);
        assert(x % level_scale == 0);
        trace.d[index] = x/level_scale;
        trace.h[index] = h[i];
        const I upper = i < 2 ? parts.high.left[i] : parts.high.right[i-2];
        const I lower = i < 2 ? parts.low.left[i] : parts.low.right[i-2];
        static_assert(sizeof(long) == sizeof(I));
        trace.projected[index] = (Z(long(upper)) << 32)+long(lower);
    }
}

template<bool scalar>
Quarters project(const Stream<scalar>& m, const Weights& weights, int col, const Lifted& k,
                 const Columns& row, Quarters& beta, Quarters& level, Trace* trace) {
    for (int r = 0; r < 4; ++r) beta[r] = bytes(m.diagonal.data()+col+r*m.j);
    if constexpr (!scalar) {
        if (m.label.k == 1) {
            const auto a = veorq_s32(beta[0], beta[2]);
            const auto b = veorq_s32(beta[1], beta[3]);
            for (int r = 0; r < 4; ++r) beta[r] = veorq_s32(beta[r], r%2 ? a : b);
        }
    }
    std::array<Dot, 4> local, side{};
    for (int r = 0; r < 4; ++r) {
        static_assert(level_scale == (1 << 18));
        Lane total = vshlq_n_s32(beta[r], 18);
        for (Lane digit : row[r]) total = vaddq_s32(total, digit);
        level[r] = vshrq_n_s32(vshlq_n_s32(total, 13), 13);
        local[r] = linear(row[r], weights.mult.local.terms.data());
        term(local[r], level[r], weights.local.low);
        if constexpr (!scalar) {
            side[r] = linear(row[r], weights.mult.shifted.terms.data());
            term(side[r], level[r], weights.side.low);
        }
    }
    const auto rotated = root_times(side);
    const auto wt = root_times(level);
    Quarters h;
    for (int r = 0; r < 4; ++r) {
        const int offset = col+r*m.j;
        ProjectionParts parts{local[r]+rotated[r], {}};
        term(parts.high, level[r], weights.local.high);
        if constexpr (!scalar) term(parts.high, wt[r], weights.side.high);
        h[r] = parts.round(m.draws.data()+offset);
        if (trace) record(*trace, offset, k[r], row[r], level[r], parts, h[r], m.u, m.v, m.mod);
    }
    return h;
}

template<bool scalar>
inline Lane emission(const Coefficients& c, int s, const Digits& row, Lane level,
                     Lane h, Lane rotated, Lane prev) {
    Dot sum{};
    if (s < 5) {
        sum = linear(row, c.emit.weights.data());
        term(sum, level, c.emit.level);
    } else {
        term(sum, row[s-5], c.emit.weights[s-5]);
    }
    term(sum, h, -c.real);
    if constexpr (!scalar) term(sum, rotated, -c.radical);
    term(sum, prev, c.one);
    return c.reduce(sum);
}

template<bool scalar>
void emit(Stream<scalar>& m, const Weights& weights, int col, const Columns& row,
          const Quarters& beta, const Quarters& level, const Quarters& h, const Quarters& prior) {
    const auto w = root_times(h);
    for (int r = 0; r < 4; ++r) {
        const int index = col+r*m.j;
        const Lane prev = vextq_s32(prior[r], h[r], 3);
        const Lane parity = veorq_s32(beta[r], vandq_s32(prev, vdupq_n_s32(1)));
        store_bits(m.parity.data()+index, parity);
        for (int s = 0; s < 11; ++s) {
            const auto& c = weights.fields[s];
            const Lane value = emission<scalar>(c, s, row[r], level[r], h[r], w[r], prev);
            store(m.images[s].data()+index, positive(value, vdupq_n_s32(c.q)));
        }
    }
}

template<bool scalar, class Output>
void sweep(Stream<scalar>& m, const Weights& weights, Trace* trace, const Output& output) {
    Columns delay{}, row;
    Quarters prior{}, beta, level;
    uint32x4_t maximum = vdupq_n_u32(0);
    // Seed just the final lanes. Their predecessor is in the same packet.
    for (int pos = -4; pos < m.j; pos += 4) {
        const int col = pos < 0 ? m.j-4 : pos;
        Lifted k;
        for (int r = 0; r < 4; ++r) {
            for (int s = 0; s < 5; ++s) {
                const Lane q = vdupq_n_s32(weights.fields[s].q);
                k[r][s] = symmetric(load(m.images[s].data()+col+r*m.j), q);
            }
        }
        transfer(m, weights, col, k, delay, row);
        const auto h = project(m, weights, col, k, row, beta, level, pos < 0 ? nullptr : trace);
        // Match the scalar assertions on every real coefficient. Scale the
        // level by 2^9 so that both tests use the same 2^27 limit.
        for (int r = 0; r < 4; ++r) {
            const auto magnitude = vreinterpretq_u32_s32(vabsq_s32(level[r]));
            maximum = vmaxq_u32(maximum, vshlq_n_u32(magnitude, 9));
            maximum = vmaxq_u32(maximum, vreinterpretq_u32_s32(vabsq_s32(h[r])));
        }
        if (pos < 0) {
            // Only lane zero of this initial packet has a fictitious predecessor.
            maximum = vsetq_lane_u32(0, maximum, 0);
            std::rotate(delay.begin(), delay.end()-1, delay.end());
            for (Lane& x : delay[0]) x = vnegq_s32(x);
            prior = {vnegq_s32(h[3]), h[0], h[1], h[2]};
        } else {
            output(m, weights, col, row, beta, level, h, prior);
            prior = h;
        }
    }
    assert(vmaxvq_u32(maximum) < (1u << 27));
}

template<bool scalar>
void carry(Stream<scalar>& m, bool triple, Trace* trace) {
    const Weights weights(m, triple);
    sweep(m, weights, trace, emit<scalar>);
}

} // namespace sign_carry
