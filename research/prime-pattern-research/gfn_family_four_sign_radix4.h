#pragma once

#include "gfn_family_four_sign_carry.h"

namespace sign_radix4 {
using namespace sign_fused;

inline void split(Lane& a, Lane& b, Lane q, Rotation root) {
    const Lane x = center(a, q);
    const Lane y = root.times(b, q);
    a = vaddq_s32(x, y);
    b = vsubq_s32(x, y);
}

// Match the single-center inverse. Only the first sum can exceed INT32_MAX.
template<bool first>
inline void join(Lane& a, Lane& b, Lane q, Rotation mirror) {
    const Lane difference = vsubq_s32(b, a);
    if constexpr (first) {
        const auto sum = vaddq_u32(vreinterpretq_u32_s32(a), vreinterpretq_u32_s32(b));
        a = vreinterpretq_s32_u32(vmlsq_u32(sum, vrshrq_n_u32(sum, 30),
                                            vreinterpretq_u32_s32(q)));
    } else {
        a = center(vaddq_s32(a, b), q);
    }
    b = mirror.times(difference, q);
}

// Four equal strides form a parent group and its two children. The second
// parent butterfly is always outside the prefix receiving adjusted roots.
struct Quartet {
    Lane a, b, c, d;

    Quartet(const U* p, U stride) :
        a(load(p)), b(load(p+stride)), c(load(p+2*stride)), d(load(p+3*stride)) {}

    void write(U* p, U stride) const {
        store(p, a);
        store(p+stride, b);
        store(p+2*stride, c);
        store(p+3*stride, d);
    }

    template<bool last>
    void forward(Lane q, Rotation ac, Rotation bd, Rotation ab, Rotation cd) {
        split(a, c, q, ac);
        split(b, d, q, bd);
        split(a, b, q, ab);
        split(c, d, q, cd);
        if constexpr (last) {
            a = positive(center(a, q), q);
            b = positive(center(b, q), q);
            c = positive(center(c, q), q);
            d = positive(center(d, q), q);
        }
    }

    template<bool first>
    void inverse(Lane q, Rotation ac, Rotation bd, Rotation ab, Rotation cd) {
        join<first>(a, b, q, ab);
        join<first>(c, d, q, cd);
        join<false>(a, c, q, ac);
        join<false>(b, d, q, bd);
    }
};

// A subtree restricts the group loop only. Strides and all root indices
// still use the total number of groups in the full transform.
template<bool last>
inline void split_pair(const Plan& plan, Words& data, U groups, const Fold* fold, U begin, U end) {
    const Lane q = vdupq_n_s32(plan.q);
    const U stride = data.size()/(4*groups);
    for (U j = begin; j < end; ++j) {
        U* p = data.data()+4*stride*j;
        const U parent = groups+j, child = 2*parent;
        const Rotation root(plan.normal[parent]);
        U i = 0;
        if (fold && groups >= 4 && groups < fold->stop) {
            assert(2*groups < fold->stop && fold->length <= stride);
            const auto& rows = fold->split;
            for (; i < fold->length; i += 4) {
                Quartet v(p+i, stride);
                const U lane = i%width;
                if (groups == 4) v.a = fold->start[j].at(lane).times(v.a, q);
                v.forward<last>(q, rows[parent-4].at(lane), root,
                                rows[child-4].at(lane), rows[child-3].at(lane));
                v.write(p+i, stride);
            }
        }
        const Rotation left(plan.normal[child]), right(plan.normal[child+1]);
        for (; i < stride; i += 4) {
            Quartet v(p+i, stride);
            v.forward<last>(q, root, root, left, right);
            v.write(p+i, stride);
        }
    }
}

template<bool last>
inline void split_pair(const Plan& plan, Words& data, U groups, const Fold* fold) {
    split_pair<last>(plan, data, groups, fold, 0, groups);
}

// groups >= 4. The final pair at groups = 1 handles normalization separately.
template<bool first>
inline void join_pair(const Plan& plan, Words& data, U groups, bool weighted, const Fold* fold,
                      U begin, U end) {
    const Lane q = vdupq_n_s32(plan.q);
    const U stride = data.size()/(4*groups);
    for (U j = begin; j < end; ++j) {
        U* p = data.data()+4*stride*j;
        const U parent = groups+j, child = 2*parent;
        const U mirror = 2*groups-1-j;
        const Rotation root(plan.normal[mirror]);
        U i = 0;
        if (fold && groups < fold->stop) {
            const auto& rows = fold->join;
            for (; i < fold->length; i += 4) {
                Quartet v(p+i, stride);
                const U lane = i%width;
                v.inverse<first>(q, rows[parent-4].at(lane), root,
                                 rows[child-4].at(lane), rows[child-3].at(lane));
                if (groups == 4) v.a = fold->finish[j].at(lane).times(v.a, q);
                v.write(p+i, stride);
            }
        } else if (!fold && weighted) {
            const Rotation scaled(plan.scaled[parent-4]);
            const Rotation left(plan.scaled[child-4]), right(plan.scaled[child-3]);
            for (; i < width; i += 4) {
                Quartet v(p+i, stride);
                v.inverse<first>(q, scaled, root, left, right);
                if (groups == 4) v.a = Rotation(plan.factor[j]).times(v.a, q);
                v.write(p+i, stride);
            }
        }
        const Rotation left(plan.normal[2*mirror+1]), right(plan.normal[2*mirror]);
        for (; i < stride; i += 4) {
            Quartet v(p+i, stride);
            v.inverse<first>(q, root, root, left, right);
            v.write(p+i, stride);
        }
    }
}

template<bool first>
inline void join_pair(const Plan& plan, Words& data, U groups, bool weighted, const Fold* fold) {
    join_pair<first>(plan, data, groups, weighted, fold, 0, groups);
}

// An odd number of binary layers leaves just the terminal-adjacent one.
template<bool inverse, bool signed_terminal = false>
inline void binary_edge(const Plan& plan, Words& data, bool weighted, const Fold* fold, U begin, U end) {
    const Lane q = vdupq_n_s32(plan.q);
    const U groups = plan.m/2;
    for (U j = begin; j < end; ++j) {
        const U index = groups+j-4;
        U* p = data.data()+2*width*j;
        for (U i = 0; i < width; i += 4) {
            Lane a = load(p+i), b = load(p+width+i);
            if constexpr (inverse) {
                if (fold && groups < fold->stop) {
                    join<!signed_terminal>(a, b, q, fold->join[index].at(i));
                    if (groups == 4) a = fold->finish[j].at(i).times(a, q);
                } else if (!fold && weighted) {
                    join<!signed_terminal>(a, b, q, Rotation(plan.scaled[index]));
                    if (groups == 4) a = Rotation(plan.factor[j]).times(a, q);
                } else {
                    join<!signed_terminal>(a, b, q, Rotation(plan.normal[2*groups-1-j]));
                }
            } else {
                if (fold && groups < fold->stop) {
                    if (groups == 4) a = fold->start[j].at(i).times(a, q);
                    split(a, b, q, fold->split[index].at(i));
                } else {
                    split(a, b, q, Rotation(plan.normal[groups+j]));
                }
                if constexpr (!signed_terminal) {
                    a = positive(center(a, q), q);
                    b = positive(center(b, q), q);
                }
            }
            store(p+i, a);
            store(p+width+i, b);
        }
    }
}

template<bool inverse, bool signed_terminal = false>
inline void binary_edge(const Plan& plan, Words& data, bool weighted, const Fold* fold) {
    binary_edge<inverse, signed_terminal>(plan, data, weighted, fold, 0, plan.m/2);
}

template<bool signed_terminal = false, bool signed_output = false>
inline void finish_pair(const Plan& plan, Words& data) {
    const Lane q = vdupq_n_s32(plan.q);
    const U stride = data.size()/4;
    const Rotation left(plan.normal[3]), right(plan.normal[2]);
    Twiddle scale = plan.normalization;
    if constexpr (signed_terminal) {
        // One multiply by R in the existing normalization cancels every dot's 1/R.
        scale = Twiddle::make((uint64_t(scale.value) << 32) % plan.q, plan.q);
    }
    const Rotation norm(scale);
    const U product = scale.multiply(plan.normal[1].value, plan.q);
    const Rotation rotated(Twiddle::make(product, plan.q));
    const auto decode = [q](Lane x) {
        if constexpr (signed_output) return x;
        return positive(x, q);
    };
    // Both final inputs fit signed lanes by the single-center tree bound.
    for (U i = 0; i < stride; i += 4) {
        Quartet v(data.data()+i, stride);
        join<false>(v.a, v.b, q, left);
        join<false>(v.c, v.d, q, right);
        store(data.data()+i, decode(norm.times(vaddq_s32(v.a, v.c), q)));
        store(data.data()+i+stride, decode(norm.times(vaddq_s32(v.b, v.d), q)));
        store(data.data()+i+2*stride, decode(rotated.times(vsubq_s32(v.c, v.a), q)));
        store(data.data()+i+3*stride, decode(rotated.times(vsubq_s32(v.d, v.b), q)));
    }
}

template<bool signed_terminal = false>
inline void paired_field(const Plan& plan, const Field& field, Words& data,
                         bool weighted, const Fold* fold) {
    U groups = 1;
    while (4*groups < plan.m) {
        split_pair<false>(plan, data, groups, fold);
        groups *= 4;
    }
    const bool paired = 4*groups == plan.m;
    if (paired) split_pair<!signed_terminal>(plan, data, groups, fold);
    else binary_edge<false, signed_terminal>(plan, data, weighted, fold);

    if constexpr (signed_terminal) {
        if (fold) sign_lanes::terminal<true>(plan, data, fold);
        else sign_lanes::terminal<false>(plan, data, nullptr);
    } else {
        if (fold) direct_wrap<true>(plan, field, data, fold);
        else direct_wrap<false>(plan, field, data, nullptr);
    }

    if (paired) join_pair<!signed_terminal>(plan, data, groups, weighted, fold);
    else binary_edge<true, signed_terminal>(plan, data, weighted, fold);
    for (groups /= 4; groups > 1; groups /= 4)
        join_pair<false>(plan, data, groups, weighted, fold);
    finish_pair<signed_terminal>(plan, data);
}

template<bool scalar>
std::vector<Fold> tables(const Machine<scalar>& machine) {
    std::vector<Fold> folds;
    folds.reserve(5);
    for (int h = 0; h < 5; ++h)
        folds.emplace_back(machine.plan[h], machine.filters[h], !scalar && machine.label.k != 0);
    return folds;
}

template<bool scalar, bool signed_terminal = false, bool fast_carry = false>
void paired_square(Machine<scalar>& machine, const std::vector<Fold>& folds,
                   bool triple, Trace* trace = nullptr) {
    machine.prepare_square();
    const bool weighted = !scalar && machine.label.k != 0;
    for (int slot = 0; slot < 11; ++slot) {
        const auto* fold = slot < 5 ? &folds[slot] : nullptr;
        paired_field<signed_terminal>(machine.plan[slot], machine.mod[slot], machine.images[slot], weighted, fold);
    }
    if constexpr (fast_carry) sign_carry::carry(machine, triple, trace);
    else machine.carry(triple, trace);
}

} // namespace sign_radix4
