#pragma once

#include "gfn_family_four_sign_linear.h"

namespace sign_passes {
using namespace sign_radix4;
using sign_linear::Chain;

// Hold one strided column from each leaf. At each node the first
// butterfly lies in the adjusted prefix, if this column has one.
template<U count, bool inverse, bool adjusted>
inline __attribute__((always_inline))
void tree(Lane* x, Lane q, const Plan& plan, U node, U mirror,
          const ScaleRow* rows, U lane) {
    constexpr U half = count/2;
    if constexpr (inverse && half > 1) {
        tree<half, true, adjusted>(x, q, plan, 2*node, 2*mirror+1, rows, lane);
        tree<half, true, adjusted>(x+half, q, plan, 2*node+1, 2*mirror, rows, lane);
    }

    const Rotation ordinary(plan.normal[inverse ? mirror : node]);
    #pragma clang loop unroll(full)
    for (U i = 0; i < half; ++i) {
        const Rotation root = adjusted && i == 0 ? rows[node-4].at(lane) : ordinary;
        if constexpr (inverse) join<false>(x[i], x[i+half], q, root);
        else split(x[i], x[i+half], q, root);
    }

    if constexpr (!inverse && half > 1) {
        tree<half, false, adjusted>(x, q, plan, 2*node, 2*mirror+1, rows, lane);
        tree<half, false, adjusted>(x+half, q, plan, 2*node+1, 2*mirror, rows, lane);
    }
}

template<U count, bool inverse, bool adjusted>
inline void columns(const Plan& plan, U* p, U stride, U groups, U j,
                    const Fold* fold, U start, U stop) {
    const Lane q = vdupq_n_s32(plan.q);
    const ScaleRow* rows = nullptr;
    if constexpr (adjusted) rows = (inverse ? fold->join : fold->split).data();
    for (U i = start; i < stop; i += 4) {
        Lane x[count];
        #pragma clang loop unroll(full)
        for (U a = 0; a < count; ++a) x[a] = load(p+i+a*stride);
        const U lane = i%width;
        if constexpr (adjusted && !inverse) {
            if (groups == 4) x[0] = fold->start[j].at(lane).times(x[0], q);
        }
        tree<count, inverse, adjusted>(x, q, plan, groups+j, 2*groups-1-j, rows, lane);
        if constexpr (adjusted && inverse) {
            if (groups == 4) x[0] = fold->finish[j].at(lane).times(x[0], q);
        }
        #pragma clang loop unroll(full)
        for (U a = 0; a < count; ++a) store(p+i+a*stride, x[a]);
    }
}

template<U count, bool inverse>
inline void wide(const Plan& plan, Words& data, U groups, const Fold* fold) {
    static_assert(count == 8 || count == 16);
    const U stride = data.size()/(groups*count);
    const U prefix = fold && groups < fold->stop ? fold->length : 0;
    assert(stride >= width && prefix <= stride);
    for (U j = 0; j < groups; ++j) {
        U* p = data.data()+j*count*stride;
        if (prefix) columns<count, inverse, true>(plan, p, stride, groups, j, fold, 0, prefix);
        columns<count, inverse, false>(plan, p, stride, groups, j, fold, prefix, stride);
    }
}

// The fold can end only between passes. The opening and normalization
// use their original two layers. Use the same cuts for the fixed fields.
struct Pass {
    U groups, count;
};

struct Schedule {
    std::array<Pass, 8> passes;
    int size = 0;

    Schedule(U m, int mode) {
        assert(m >= 8 && m <= (1u << 18) && !(m & (m-1)));
        assert(mode >= 1 && mode <= 3);
        for (U groups = 4; groups < m; ) {
            const U boundary = groups < 1024 ? std::min(m, 1024u) : m;
            const bool sixteen = mode == 2 || (mode == 3 && groups >= 1024);
            const U count = std::min(boundary/groups, sixteen ? 16u : 8u);
            assert(size < int(passes.size()) && (count != 2 || 2*groups == m));
            passes[size++] = {groups, count};
            groups *= count;
        }
    }
};

template<bool inverse>
inline void apply_pass(const Plan& plan, Words& data, const Fold* fold, Pass pass) {
    const U g = pass.groups;
    switch (pass.count) {
        case 16: wide<16, inverse>(plan, data, g, fold); break;
        case 8: wide<8, inverse>(plan, data, g, fold); break;
        case 4:
            if constexpr (inverse) join_pair<false>(plan, data, g, false, fold);
            else split_pair<false>(plan, data, g, fold);
            break;
        case 2: binary_edge<inverse, true>(plan, data, false, fold); break;
        default: std::abort();
    }
}

inline void field(const Plan& plan, Words& data, const Fold* fold, const Schedule& schedule) {
    split_pair<false>(plan, data, 1, fold);
    for (int i = 0; i < schedule.size; ++i)
        apply_pass<false>(plan, data, fold, schedule.passes[i]);
    if (fold) sign_lanes::terminal<true>(plan, data, fold);
    else sign_lanes::terminal<false>(plan, data, nullptr);
    for (int i = schedule.size-1; i >= 0; --i)
        apply_pass<true>(plan, data, fold, schedule.passes[i]);
    finish_pair<true, true>(plan, data);
}

inline void step(const Chain& chain, bool triple, bool last, int mode, Trace* trace = nullptr) {
    if (mode == 0) return chain.step(triple, last, 2, trace);
    auto& machine = chain.m;
    machine.prepare_square();
    const Schedule schedule(machine.plan[0].m, mode);
    for (int i = 0; i < 11; ++i) {
        const Fold* fold = i < 5 ? &chain.folds[i] : nullptr;
        field(machine.plan[i], machine.images[i], fold, schedule);
    }
    chain.carry<true>(triple, last, trace);
}

inline void run(const Chain& chain, std::string_view bits, int mode) {
    if (mode == 0) return chain.run(bits, 2);
    for (size_t i = 0; i < bits.size(); ++i)
        step(chain, bits[i] == '1', i+1 == bits.size(), mode);
}
} // namespace sign_passes
