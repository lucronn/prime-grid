#pragma once

#include "gfn_family_four_sign_restart.h"
#include <arm_neon.h>

namespace sign_vector {
using namespace sign_restart;

using Lane = int32x4_t;

inline Lane load(const U* data) {
    return vreinterpretq_s32_u32(vld1q_u32(data));
}

inline void store(U* data, Lane value) {
    vst1q_u32(data, vreinterpretq_u32_s32(value));
}

// All eleven q are within 3% of 2^30. On |x| <= 1.5q this
// leaves |r| < .545q. The low products are taken modulo 2^32.
inline Lane center(Lane x, Lane q) {
    return vmlsq_s32(x, vrshrq_n_s32(x, 30), q);
}

inline Lane positive(Lane x, Lane q) {
    return vaddq_s32(x, vandq_s32(vshrq_n_s32(x, 31), q));
}

struct Rotation {
    Lane value, quotient;

    explicit Rotation(Twiddle t) :
        value(vdupq_n_s32(t.value)),
        quotient(vdupq_n_s32((t.quotient+1u) >> 1)) {}

    Rotation(Lane v, Lane h) : value(v), quotient(h) {}

    Lane times(Lane x, Lane q) const {
        Lane estimate = vqrdmulhq_s32(x, quotient);
        return vmlsq_s32(vmulq_s32(x, value), estimate, q);
    }
};

inline void evaluate(const Plan& plan, Words& data) {
    const Lane q = vdupq_n_s32(plan.q);
    for (U groups = 1; groups < plan.m; groups *= 2) {
        const U half = data.size()/(2*groups);
        for (U group = 0; group < groups; ++group) {
            Rotation factor(plan.normal[groups+group]);
            U* p = data.data()+2*half*group;
            for (U i = 0; i < half; i += 4) {
                const Lane a = center(load(p+i), q);
                const Lane b = factor.times(load(p+i+half), q);
                store(p+i, vaddq_s32(a, b));
                store(p+i+half, vsubq_s32(a, b));
            }
        }
    }
    for (size_t i = 0; i < data.size(); i += 4)
        store(data.data()+i, positive(center(load(data.data()+i), q), q));
}

inline void interpolate(const Plan& plan, Words& data, bool weighted, Twiddle normalization) {
    const U m = plan.m;
    const Lane q = vdupq_n_s32(plan.q);
    for (U groups = m/2; groups; groups /= 2) {
        const U half = data.size()/(2*groups);
        for (U group = 0; group < groups; ++group) {
            U* p = data.data()+2*half*group;
            const Rotation mirror(plan.normal[2*groups-1-group]);
            U begin = 0;
            // The pending scale only follows the first unresolved octet.
            if (weighted && groups >= 4) {
                const Rotation scaled(plan.scaled[groups-4+group]);
                for (U i = 0; i < width; i += 4) {
                    const Lane a = center(load(p+i), q);
                    const Lane b = center(load(p+i+half), q);
                    Lane sum = vaddq_s32(a, b);
                    if (groups == 4) sum = Rotation(plan.factor[group]).times(sum, q);
                    store(p+i, sum);
                    store(p+i+half, scaled.times(vsubq_s32(b, a), q));
                }
                begin = width;
            }
            for (U i = begin; i < half; i += 4) {
                const Lane a = center(load(p+i), q);
                const Lane b = center(load(p+i+half), q);
                store(p+i, vaddq_s32(a, b));
                store(p+i+half, mirror.times(vsubq_s32(b, a), q));
            }
        }
    }
    const Rotation norm(normalization);
    for (size_t i = 0; i < data.size(); i += 4)
        store(data.data()+i, positive(norm.times(load(data.data()+i), q), q));
}

// Eight q-by-q terms fit in a single unsigned word. The high half
// wraps by t at J^8=t. Avoid a hardware integer divide on each sum.
template<bool square>
void octets(const Plan& plan, const Field& field, Words& data, const Words* other,
            const Twiddle* wraps = nullptr) {
    const U q = plan.q;
    if (!wraps) wraps = plan.normal.data()+plan.m/2;
    for (U t = 0; t < plan.m; ++t) {
        U* p = data.data()+t*width;
        uint64_t sums[2*width] = {};
        if constexpr (square) {
            for (U i = 0; i < width; ++i) {
                sums[i+i] += uint64_t(p[i])*p[i];
                for (U j = i+1; j < width; ++j)
                    sums[i+j] += 2ULL*p[i]*p[j];
            }
        } else {
            const U* r = other->data()+t*width;
            for (U i = 0; i < width; ++i)
                for (U j = 0; j < width; ++j)
                    sums[i+j] += uint64_t(p[i])*r[j];
        }
        const Twiddle root = wraps[t/2];
        for (U i = 0; i < width; ++i) {
            const U lo = field.positive(sums[i]);
            const U hi = root.multiply(field.positive(sums[i+width]), q);
            p[i] = (t&1) ? subtract(lo, hi, q) : add(lo, hi, q);
        }
    }
}

struct State {
    Images data;
    std::vector<uint8_t> parity;
};

template<bool scalar>
struct Machine : Stream<scalar> {
    using Base = Stream<scalar>;
    using Base::images;
    using Base::parity;
    using Base::n;
    using Base::diagonal;
    using Base::mod;
    using Base::plan;
    using Base::label;
    Words scratch, bits_left;
    unsigned squares = 0, products = 0;

    Machine(const Lift& lift, int count, int sign, const Label& label) :
        Base(lift, count, sign, label), scratch(count), bits_left(count) {
        for (const auto& field : mod)
            assert(field.q >= 1050000000 && field.q <= 1104000000 && U(2*n) < field.q);
    }

    State save_state() const {
        return {images, parity};
    }

    void load_state(const State& state) {
        images = state.data;
        parity = state.parity;
    }

    template<bool fast>
    void transform(const Plan& p, Words& data) const {
        if constexpr (fast) evaluate(p, data);
        else forward(p, data);
    }

    // In one existing field the true signed low-bit convolution
    // lies in [-n,n]. Restore the sign before taking its parity.
    template<bool fast>
    void product_bits(const State& other) {
        auto& p = plan[0];
        const Field& field = mod[0];
        for (int i = 0; i < n; ++i) {
            bits_left[i] = parity[i];
            scratch[i] = other.parity[i];
        }
        transform<fast>(p, bits_left);
        transform<fast>(p, scratch);
        octets<false>(p, field, bits_left, &scratch);
        const Twiddle norm = Twiddle::make(p.q-(p.q-1)/p.m, p.q);
        if constexpr (fast) {
            interpolate(p, bits_left, false, norm);
        } else {
            // Restore the transform's normal scaling after this extra pass.
            const Twiddle saved = p.normalization;
            p.normalization = norm;
            inverse<plain>(p, bits_left);
            p.normalization = saved;
        }
        for (int i = 0; i < n; ++i) {
            const int value = field.center(bits_left[i]);
            assert(std::abs(value) <= n);
            diagonal[i+1 == n ? 0 : i+1] = value & 1;
        }
    }

    void prepare_square() {
        ++squares;
        for (int i = 0; i < n/2; ++i) {
            diagonal[2*i] = 0;
            diagonal[2*i+1] = parity[i] ^ parity[i+n/2];
        }
    }

    template<bool fast, bool square>
    void operation(bool triple, const State* other, Trace* trace) {
        if constexpr (square) {
            prepare_square();
        } else {
            ++products;
            product_bits<fast>(*other);
        }
        for (int slot = 0; slot < 11; ++slot) {
            const auto& p = plan[slot];
            auto& data = images[slot];
            transform<fast>(p, data);
            if constexpr (!square) {
                scratch = other->data[slot];
                transform<fast>(p, scratch);
            }
            if constexpr (square && !fast) terminal(p, data);
            else octets<square>(p, mod[slot], data, &scratch);
            if (slot < 5) this->filters[slot].apply(data, mod[slot]);
            const bool weighted = !scalar && label.k != 0;
            if constexpr (fast) interpolate(p, data, weighted, p.normalization);
            else apply(weighted ? deferred : plain, p, data);
        }
        this->carry(triple, trace);
    }

    template<bool fast = true>
    void square(bool triple, Trace* trace = nullptr) {
        operation<fast, true>(triple, nullptr, trace);
    }

    template<bool fast = true>
    void multiply(const State& other, Trace* trace = nullptr) {
        operation<fast, false>(false, &other, trace);
    }
};

// The original seven planes plus two sums over the entire payload.
// A valid immutable record detects any one or two changed words.
struct Protected : FieldCopy {
    static constexpr uint64_t prime = (1ULL << 32)-5;
    std::array<U, 2> sums;

    template<bool scalar>
    explicit Protected(const Machine<scalar>& machine) : FieldCopy(machine) {}

    std::array<U, 2> checksum() const {
        uint64_t total = 0, moment = 0;
        for (const auto& row : planes) {
            for (size_t start = 0; start < row.size(); start += 4096) {
                const size_t stop = std::min(start+4096, row.size());
                for (size_t i = start; i < stop; ++i) {
                    total += row[i];
                    moment += total;
                }
                total %= prime;
                moment %= prime;
            }
        }
        return {U(total), U(moment)};
    }

    void capture(const Images& data) {
        FieldCopy::capture(data);
        sums = checksum();
    }

    template<bool scalar>
    bool restore(Machine<scalar>& machine) const {
        return checksum() == sums && FieldCopy::restore(machine);
    }
};

} // namespace sign_vector
