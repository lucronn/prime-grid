#include <gfn_pair_transform.cuh>
#include <centered.cuh>
#include <array>
#include <cassert>
#include <cstdio>
#include <cstring>
#include <memory>
#include <random>

namespace ref = pair_transform::detail;
namespace now = centered::detail;
using oriented::S;
using oriented::I;
using oriented::U;
using Words = std::array<S,16>;

struct Caps {
    S q, initial, first, second;
};

constexpr Caps caps[] = {
#include <bounds.h>
};

struct Counts {
    int words = 0, changed = 0, negative = 0, ties = 0;
};

template<int Base>
void check(const pair_transform::Bank& old, const centered::Bank& trial,
           const Caps& cap, Counts& counts, std::mt19937& rng) {
    const S q = cap.q;
    const S limit = Base==2 ? cap.initial : cap.first;
    const S result_cap = Base==2 ? cap.first : cap.second;
    constexpr int offset = Base==2 ? 0 : 256;
    constexpr S half = 1 << 29;
    const S edges[] = {limit,-limit,limit-1,1-limit,0,-1,1,q,-q,
                       -3*half-1,-3*half,-3*half+1,-half-1,-half,1-half,
                       half-1,half,half+1,3*half-1,3*half,3*half+1};
    std::uniform_int_distribution<S> random_word(-limit,limit);
    for (int row=0; row<Base; ++row) {
        for (int test=0; test<64; ++test) {
            Words input{};
            for (int i=0; i<16; ++i) {
                input[i] = test<21 ? edges[(test+i)%21] : random_word(rng);
                assert(std::abs(I(input[i])) <= limit);
            }
            ref::ColumnWords x;
            now::ColumnWords y;
            static_assert(sizeof(x)==sizeof(input) && sizeof(y)==sizeof(input));
            std::memcpy(&x,input.data(),sizeof(x));
            std::memcpy(&y,input.data(),sizeof(y));
            const auto a = ref::stripe_run<false,Base>(x,old.stripe[0]+offset+row);
            const auto b = now::stripe_run<false,Base>(y,trial.stripe[0]+offset+row);
            const auto ordinary = now::column_run<false,4,Base>(y,q,&trial,Base+row);
            assert(std::memcmp(&b,&ordinary,sizeof(b))==0);
            Words before{}, after{};
            std::memcpy(before.data(),&a,sizeof(a));
            std::memcpy(after.data(),&b,sizeof(b));
            for (int j=0; j<16; ++j) {
                assert(std::abs(I(after[j])) <= result_cap);
                assert((I(after[j])-before[j])%q == 0);
                counts.changed += after[j] != before[j];
                ++counts.words;
            }
        }
    }
    // A half-tie rounds upward even for a negative plain input. A stale
    // subtraction of q changes the representative but is invisible modulo q.
    for (S sample: {-3*half,-half,half,3*half}) {
        const S folded = now::half_fold(sample,-q);
        const I shift = (I(sample)+half)/(2*half);
        assert(folded == I(sample)-shift*q);
        ++counts.ties;
        if (shift) {
            const S damaged = now::half_fold(sample,1-q);
            assert((I(damaged)-folded)%q != 0);
            ++counts.negative;
        }
    }
}

int main() {
    Counts counts;
    std::mt19937 rng(20261221261u & 0xffffffffu);
    auto original = std::make_unique<pair_transform::Bank>();
    auto trial = std::make_unique<centered::Bank>();
    for (const auto& cap: caps) {
        ref::make_roots(original.get(),cap.q);
        static_assert(sizeof(*original)==sizeof(*trial));
        std::memcpy(trial.get(), original.get(), sizeof(*trial));
        check<2>(*original,*trial,cap,counts,rng);
        check<32>(*original,*trial,cap,counts,rng);
    }
    assert(counts.words==11*34*64*16 && counts.changed>0);
    assert(counts.ties==88 && counts.negative==66);
    std::printf("matched %d, changed representatives %d, half ties %d, damaged factors %d\n",
                counts.words,counts.changed,counts.ties,counts.negative);
}
