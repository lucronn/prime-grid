// Compare strided groups with single binary layers and canonical arithmetic.
#include "gfn_family_four_sign_passes.h"
#include "gfn_family_four_sign_ends.h"

#ifdef NDEBUG
#error Enable field checks
#endif

namespace {
using namespace sign_passes;
struct Counts {
    uint64_t images = 0, words = 0, changes = 0;
    uint64_t terminal_words = 0, representatives = 0, bypasses = 0;
};

void binary(Words& data, const Plan& plan, const Fold* fold, U g, bool inverse) {
    const Lane q = vdupq_n_s32(plan.q);
    const U half = data.size()/(2*g);
    for (U j = 0; j < g; ++j) {
        U* row = data.data()+2*half*j;
        const Rotation normal(plan.normal[inverse ? 2*g-1-j : g+j]);
        for (U i = 0; i < half; i += 4) {
            const bool adjusted = fold && g < fold->stop && i < fold->length;
            Rotation w = normal;
            if (adjusted) w = (inverse ? fold->join : fold->split)[g+j-4].at(i%width);
            Lane a = load(row+i), b = load(row+i+half);
            if (inverse) {
                join<false>(a, b, q, w);
                if (adjusted && g == 4) a = fold->finish[j].at(i%width).times(a, q);
            } else {
                if (adjusted && g == 4) a = fold->start[j].at(i%width).times(a, q);
                split(a, b, q, w);
            }
            store(row+i, a);
            store(row+i+half, b);
        }
    }
}

void compare(const Plan& plan, Words& wanted, Words& actual, const Fold* fold,
             Pass pass, bool inverse, Counts& counts) {
    const U end = pass.groups*pass.count;
    if (inverse) {
        apply_pass<true>(plan, actual, fold, pass);
        for (U g = end/2; g >= pass.groups; g /= 2) binary(wanted, plan, fold, g, true);
    } else {
        apply_pass<false>(plan, actual, fold, pass);
        for (U g = pass.groups; g < end; g *= 2) binary(wanted, plan, fold, g, false);
    }
    assert(wanted == actual);
    ++counts.images;
    counts.words += actual.size();
}

void check(U n, U q, bool filtered, const Element& radix, Counts& counts) {
    const Plan plan(q, n, 1, 1);
    const Field modulus(q);
    const Filter filter(plan, radix, 1);
    const Fold table(plan, filter, false);
    const Fold* fold = filtered ? &table : nullptr;
    std::mt19937 generator(q+n);
    Words input(n), canonical(n);
    for (U i = 0; i < n; ++i) {
        const int edge[] = {0, 1, -1, int(q)-1, 1-int(q), 1<<29, -(1<<29), int(q/2)};
        // The sampled interval can contain more than INT32_MAX points.
        const int64_t value = i%23 < 8 ? edge[i%23] : int64_t(generator()%(2*q-1))-(q-1);
        assert(value > -int(q) && value < int(q));
        input[i] = U(value);
        canonical[i] = value < 0 ? int(q)+value : value;
    }
    forward(plan, canonical);
    terminal(plan, canonical);
    if (filtered) filter.apply(canonical, modulus);
    apply(plain, plan, canonical);

    Words baseline = input;
    tile_field<false, true>(plan, baseline, false, fold, 0);
    finish_pair<true, true>(plan, baseline);
    for (U i = 0; i < n; ++i) {
        const int v = int32_t(baseline[i]);
        assert((v < 0 ? v+int(q) : v) == int(canonical[i]));
    }
    if (sign_ends::supported(plan, fold)) {
        if (filtered && !sign_ends::nonzero(*fold, plan.m)) ++counts.bypasses;
        for (int mode : {1, 2, 3}) {
            Words actual = input;
            sign_ends::field(plan, actual, fold, mode);
            if (mode < 3 || !filtered || !sign_ends::nonzero(*fold, plan.m)) {
                assert(actual == baseline);
            }
            for (U i = 0; i < n; ++i) {
                const int v = int32_t(actual[i]);
                assert((v < 0 ? v+int(q) : v) == int(canonical[i]));
                counts.representatives += actual[i] != baseline[i];
            }
            counts.terminal_words += n;
        }
    }
    for (int mode : {1, 2, 3}) {
        const Schedule schedule(plan.m, mode);
        Words actual = input;
        split_pair<false>(plan, actual, 1, fold);
        Words wanted = actual;
        U groups = 4;
        for (int i = 0; i < schedule.size; ++i) {
            const Pass p = schedule.passes[i];
            assert(p.groups == groups);
            groups *= p.count;
            compare(plan, wanted, actual, fold, p, false, counts);
        }
        assert(groups == plan.m);
        if (filtered) sign_lanes::terminal<true>(plan, actual, fold);
        else sign_lanes::terminal<false>(plan, actual, nullptr);
        wanted = actual;
        Words altered;
        if (n == 1u << 21) altered = actual;
        for (int i = schedule.size-1; i >= 0; --i)
            compare(plan, wanted, actual, fold, schedule.passes[i], true, counts);
        finish_pair<true, true>(plan, actual);
        assert(actual == baseline);
        if (n == 1u << 21) {
            assert(2*schedule.size+2 == (mode == 1 ? 14 : mode == 2 ? 10 : 12));
            // Reverse the terminal order of the first two 8-word blocks
            // at a pass boundary. Subsequent invertible joins must expose it.
            std::swap_ranges(altered.begin(), altered.begin()+width, altered.begin()+width);
            for (int i = schedule.size-1; i >= 0; --i)
                apply_pass<true>(plan, altered, fold, schedule.passes[i]);
            finish_pair<true, true>(plan, altered);
            assert(altered != baseline);
            ++counts.changes;
        }
    }
}
} // namespace

int main() {
    Fields fields;
    for (auto& q : fields) std::cin >> q;
    Z z;
    std::cin >> z;
    assert(std::cin && z > 0);
    const Element radix{4*z*z*z*z, 0};
    Counts counts;
    for (U n = 64; n <= (1u << 21); n *= 2) {
        for (U i = 0; i < fields.size(); ++i) check(n, fields[i], i < 5, radix, counts);
        std::cout << "Length, cumulative images, words, altered terminals " << n << ' '
                  << counts.images << ' ' << counts.words << ' ' << counts.changes << std::endl;
    }
    assert(counts.changes == 33 && counts.bypasses == 0);
    check(32768, fields[0], true, Element{0, 0}, counts);
    assert(counts.bypasses == 1);
    std::cout << "Terminal words, different representatives, zero projection tests "
              << counts.terminal_words << ' ' << counts.representatives << ' '
              << counts.bypasses << std::endl;
}
