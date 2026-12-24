#pragma once

#include "gfn_family_four_sign_vector.h"

namespace sign_fused {
using namespace sign_vector;

// Eight different multipliers, split into two four-lane rotations.
struct ScaleRow {
    std::array<int32_t, width> value, quotient;

    void set(U i, U factor, U q) {
        const Twiddle t = Twiddle::make(factor, q);
        value[i] = t.value;
        quotient[i] = (t.quotient+1u) >> 1;
    }

    Rotation at(U offset) const {
        return Rotation(vld1q_s32(value.data()+offset), vld1q_s32(quotient.data()+offset));
    }
};

static_assert(sizeof(ScaleRow) == 64 && sizeof(Twiddle) == 8);

struct Fold {
    U stop, length;
    std::array<ScaleRow, 4> start, finish;
    std::vector<ScaleRow> split, join;
    std::vector<Twiddle> wrap, correction;

    Fold(const Plan& plan, const Filter& filter, bool weighted) :
        stop(std::min(4u << 8, plan.m)), length(width*plan.m/stop),
        split(stop-4), join(stop-4), wrap(plan.m/2), correction(plan.m) {
        const U q = plan.q;
        for (U block = 0; block < 4; ++block) {
            const U delta = filter.delta[block].value;
            const U unit = weighted ? plan.factor[block].value : 1;
            const U base = delta ? delta : 1;
            const U inverse = power(base, q-2, q);
            U a = 1, b = unit;
            for (U i = 0; i < width; ++i) {
                start[block].set(i, a, q);
                finish[block].set(i, b, q);
                a = uint64_t(a)*base % q;
                b = uint64_t(b)*inverse % q;
            }
            // X^8 = t/delta^8. At delta=0 keep the ordinary square.
            const U scale = power(inverse, width, q);
            for (U t = block*plan.m/4; t < (block+1)*plan.m/4; t += 2) {
                const auto root = plan.normal[plan.m/2+t/2];
                wrap[t/2] = Twiddle::make(root.multiply(scale, q), q);
                for (U i : {t, t+1}) {
                    // 1 + delta^7 * delta/(t-delta^8) = t/(t-delta^8).
                    const U extra = filter.first[i].multiply(filter.powers[block][7], q);
                    correction[i] = Twiddle::make(delta ? add(1, extra, q) : 0, q);
                }
            }
        }
        for (U groups = 4; groups < stop; groups *= 2) {
            for (U j = 0; j < groups; ++j) {
                const U block = 4*j/groups, index = groups-4+j;
                const auto root = plan.normal[groups+j];
                const auto mirror = plan.normal[2*groups-1-j];
                for (U i = 0; i < width; ++i) {
                    split[index].set(i, root.multiply(start[block].value[i], q), q);
                    join[index].set(i, mirror.multiply(finish[block].value[i], q), q);
                }
            }
        }
    }

    size_t bytes() const {
        return (8+split.size()+join.size())*sizeof(ScaleRow)
             + (wrap.size()+correction.size())*sizeof(Twiddle);
    }
};

inline void split_lanes(U* p, U half, Lane q, Rotation root) {
    const Lane a = center(load(p), q);
    const Lane b = root.times(load(p+half), q);
    store(p, vaddq_s32(a, b));
    store(p+half, vsubq_s32(a, b));
}

inline void evaluate_fold(const Plan& plan, Words& data, const Fold& fold) {
    const Lane q = vdupq_n_s32(plan.q);
    for (U groups = 1; groups < plan.m; groups *= 2) {
        const U half = data.size()/(2*groups);
        for (U j = 0; j < groups; ++j) {
            U* p = data.data()+2*half*j;
            U i = 0;
            if (groups == 4) {
                const auto& row = fold.start[j];
                for (U k = 0; k < fold.length; k += 4)
                    store(p+k, row.at(k%width).times(load(p+k), q));
            }
            if (groups >= 4 && groups < fold.stop) {
                const auto& row = fold.split[groups-4+j];
                for (; i < fold.length; i += width) {
                    split_lanes(p+i, half, q, row.at(0));
                    split_lanes(p+i+4, half, q, row.at(4));
                }
            }
            const Rotation root(plan.normal[groups+j]);
            for (; i < half; i += 4) split_lanes(p+i, half, q, root);
        }
    }
    for (size_t i = 0; i < data.size(); i += 4)
        store(data.data()+i, positive(center(load(data.data()+i), q), q));
}

// The single-center range certificate depends on the exact fields, root
// selection and fold depth. Input to the first join is canonical.
template<bool single>
inline void join_lanes(U* p, U half, Lane q, Rotation mirror, bool first) {
    Lane a = load(p), b = load(p+half), sum;
    if constexpr (single) {
        if (first) {
            const auto raw = vaddq_u32(vreinterpretq_u32_s32(a), vreinterpretq_u32_s32(b));
            const auto multiple = vrshrq_n_u32(raw, 30);
            sum = vreinterpretq_s32_u32(vmlsq_u32(raw, multiple, vreinterpretq_u32_s32(q)));
        } else {
            sum = center(vaddq_s32(a, b), q);
        }
    } else {
        a = center(a, q);
        b = center(b, q);
        sum = vaddq_s32(a, b);
    }
    store(p, sum);
    store(p+half, mirror.times(vsubq_s32(b, a), q));
}

template<bool single, bool folded>
void interpolate_rows(const Plan& plan, Words& data, bool weighted, const Fold* fold) {
    const Lane q = vdupq_n_s32(plan.q);
    for (U groups = plan.m/2; groups; groups /= 2) {
        const bool first = groups == plan.m/2;
        const U half = data.size()/(2*groups);
        for (U j = 0; j < groups; ++j) {
            U* p = data.data()+2*half*j;
            U i = 0;
            if constexpr (folded) {
                if (groups >= 4 && groups < fold->stop) {
                    const auto& row = fold->join[groups-4+j];
                    for (; i < fold->length; i += width) {
                        join_lanes<single>(p+i, half, q, row.at(0), first);
                        join_lanes<single>(p+i+4, half, q, row.at(4), first);
                    }
                    if (groups == 4) {
                        const auto& end = fold->finish[j];
                        for (U k = 0; k < i; k += 4)
                            store(p+k, end.at(k%width).times(load(p+k), q));
                    }
                }
            } else if (weighted && groups >= 4) {
                const Rotation scaled(plan.scaled[groups-4+j]);
                for (; i < width; i += 4)
                    join_lanes<single>(p+i, half, q, scaled, first);
                if (groups == 4) {
                    const Rotation end(plan.factor[j]);
                    for (U k = 0; k < width; k += 4)
                        store(p+k, end.times(load(p+k), q));
                }
            }
            const Rotation mirror(plan.normal[2*groups-1-j]);
            for (; i < half; i += 4) join_lanes<single>(p+i, half, q, mirror, first);
        }
    }
    const Rotation norm(plan.normalization);
    for (size_t i = 0; i < data.size(); i += 4)
        store(data.data()+i, positive(norm.times(load(data.data()+i), q), q));
}

// p[7] is only used in the initial total. It can still be a wide dot.
inline void prefix(U* p, uint64_t total, Twiddle correction, const Field& field) {
    for (U i = 0; i < 7; ++i) total += p[i];
    U next = correction.multiply(field.positive(total), field.q);
    for (U i = 0; i < 7; ++i) {
        const U old = p[i];
        p[i] = next;
        next = subtract(next, old, field.q);
    }
    p[7] = next;
}

template<bool folded>
void direct_wrap(const Plan& plan, const Field& field, Words& data, const Fold* fold) {
    const Lane q = vdupq_n_s32(plan.q);
    const auto* wraps = folded ? fold->wrap.data() : plan.normal.data()+plan.m/2;
    for (U t = 0; t < plan.m; ++t) {
        U* p = data.data()+width*t;
        Lane high = Rotation(wraps[t/2]).times(load(p+4), q);
        U wrapped[4];
        store(wrapped, positive((t&1) ? vnegq_s32(high) : high, q));
        uint64_t dots[width] = {};
        #pragma clang loop unroll(full)
        for (U i = 0; i < width; ++i) {
            #pragma clang loop unroll(full)
            for (U j = i; j < width; ++j) {
                const U right = i+j >= width ? wrapped[j-4] : p[j];
                dots[(i+j)%width] += (i == j ? 1ULL : 2ULL)*p[i]*right;
            }
        }
        for (U i = 0; i < 7; ++i) p[i] = field.positive(dots[i]);
        if constexpr (folded) {
            const Twiddle correction = fold->correction[t];
            if (correction.value) {
                prefix(p, dots[7], correction, field);
                continue;
            }
        }
        p[7] = field.positive(dots[7]);
    }
}

template<bool folded, bool wrap, bool single>
void square_field(const Plan& plan, const Field& field, Words& data,
                  bool weighted, const Filter* filter, const Fold* fold) {
    if constexpr (folded) evaluate_fold(plan, data, *fold);
    else evaluate(plan, data);
    if constexpr (wrap) {
        direct_wrap<folded>(plan, field, data, fold);
    } else if constexpr (folded) {
        octets<true>(plan, field, data, nullptr, fold->wrap.data());
        for (U t = 0; t < plan.m; ++t) {
            U* p = data.data()+width*t;
            const Twiddle correction = fold->correction[t];
            if (correction.value) prefix(p, p[7], correction, field);
        }
    } else {
        octets<true>(plan, field, data, nullptr);
    }
    if constexpr (!folded) {
        if (filter) filter->apply(data, field);
    }
    if constexpr (folded || single) interpolate_rows<single, folded>(plan, data, weighted, fold);
    else interpolate(plan, data, weighted, plan.normalization);
}

template<bool folded, bool wrap, bool single, bool scalar>
void square(Machine<scalar>& machine, const std::vector<Fold>& folds, bool triple, Trace* trace) {
    machine.prepare_square();
    const bool weighted = !scalar && machine.label.k != 0;
    for (int slot = 0; slot < 11; ++slot) {
        const auto& plan = machine.plan[slot];
        const auto& field = machine.mod[slot];
        auto& data = machine.images[slot];
        if (folded && slot < 5) {
            square_field<true, wrap, single>(plan, field, data, weighted, nullptr, &folds[slot]);
        } else {
            const Filter* filter = slot < 5 ? &machine.filters[slot] : nullptr;
            square_field<false, wrap, single>(plan, field, data, weighted, filter, nullptr);
        }
    }
    machine.carry(triple, trace);
}

} // namespace sign_fused
