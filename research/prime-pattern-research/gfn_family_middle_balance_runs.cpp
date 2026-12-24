// Compare packed roots and every position of the two generated middle runs.
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <memory>
#include <random>
#include "gfn_pair_transform.cuh"
#include "alternatives.hpp"

#ifdef NDEBUG
#error Enable the comparison against the ordinary transform.
#endif

namespace {
using namespace pair_transform;
using Words = std::array<S, 16>;

struct Totals {
    int64_t roots = 0, changed = 0, words = 0;
};

template<class OldRoots, class NewRoots>
void compare(const OldRoots& reference, const NewRoots& trial, S q, bool change,
             bool negative, Totals& totals) {
    static_assert(sizeof(reference.group) == sizeof(trial.group));
    for (size_t k = 0; k < std::size(reference.group); ++k) {
        const auto before = reference.group[k];
        const auto after = trial.group[k];
        assert(before.quotient == after.quotient);
        U recovered = U(after.value);
        if (change) {
            recovered *= U(negative ? -q : q);
            ++totals.changed;
        }
        assert(recovered == U(before.value));
        ++totals.roots;
    }
}

Words inputs(S q, bool biased, std::mt19937& rng) {
    Words x{};
    for (int i = 0; i < 16; ++i) {
        const S edges[] = {0, 1, q-1, q/2};
        const S value = i < 4 ? edges[i] : S(rng()%q);
        x[i] = biased ? value : value-q/2;
    }
    return x;
}

template<int Base, bool Inverse, class Check>
void check_run(const Bank* bank, S q, Check check, Totals& totals) {
    std::mt19937 rng(2026122402u+Base+Inverse);
    for (int start = Base; start < 2*Base; ++start) {
        auto x = inputs(q, Inverse && Base == 8192, rng);
        auto actual = x;
        detail::run<Inverse,4,Base>(x.data(),q,bank,start);
        check(actual.data(),start);
        assert(actual == x);
        totals.words += x.size();
    }
}

// Instantiate the exact generated templates in each isolated namespace.
#define COMPARE_LAYER(Name, Base, Inverse, Depth, Changed) \
    compare(detail::layer_roots<Inverse,Base,Depth>(bank.get(), start), \
            Name::detail::layer_roots<Inverse,Base,Depth>(trial.get(), start), \
            q, Changed, negative, totals)

#define DIRECTION(Name, Base, Inverse, Mask) \
    check_run<Base,Inverse>(bank.get(), q, [&](S* data, int start) { \
        COMPARE_LAYER(Name, Base, Inverse, 0, !Inverse && (Mask & 1)); \
        COMPARE_LAYER(Name, Base, Inverse, 1, Inverse && (Mask & 4)); \
        COMPARE_LAYER(Name, Base, Inverse, 2, !Inverse && (Mask & 2)); \
        COMPARE_LAYER(Name, Base, Inverse, 3, false); \
        Name::detail::run<Inverse,4,Base>(data,q,trial.get(),start); \
    }, totals)

#define CHECK_RUN(Name, Negative, LowMask, HighMask) { \
    auto trial = std::make_unique<Name::Bank>(); \
    constexpr bool negative = Negative; \
    Name::detail::make_roots(trial.get(), q); \
    DIRECTION(Name, 512, false, LowMask); \
    DIRECTION(Name, 512, true, LowMask); \
    DIRECTION(Name, 8192, false, HighMask); \
    DIRECTION(Name, 8192, true, HighMask); \
    ++cases; \
}
} // namespace

int main() {
    auto bank = std::make_unique<Bank>();
    Totals totals;
    int cases = 0, fields_seen = 0;
    S q;
    while (std::cin >> q) {
        detail::make_roots(bank.get(), q);
        ++fields_seen;
#include "cases.inc"
    }
    assert(std::cin.eof() && fields_seen == 64 && cases >= 9*fields_seen);
    assert(totals.roots == int64_t(cases)*30*(512+8192));
    assert(totals.words == int64_t(cases)*32*(512+8192));
    std::cout << "Matched cases, root reads, preconditioned reads, signed outputs "
              << cases << ' ' << totals.roots << ' ' << totals.changed << ' ' << totals.words << '\n';
}
