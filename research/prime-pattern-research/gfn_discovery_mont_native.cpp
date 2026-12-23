// Compare the actual unrolled parent and child registers in the five builds.
#include <array>
#include <cassert>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <memory>
#include <random>
#include "paired.cuh"
#include "parallel.cuh"
#include "separate.cuh"
#include "upper.cuh"
#include "folded.cuh"

namespace {
using oriented::S;
using oriented::U;
using Row = std::array<S,16>;
struct Steps {
    Row parent, child;
};

using namespace paired::detail;
using namespace parallel::detail;
using namespace separate::detail;
using namespace upper::detail;
using namespace folded::detail;

// The typed bank and words select the overloads in each generated namespace.
template<int Base, class Words, class Bank>
Steps apply(const Row& input, S q, const Bank* bank, int start) {
    static_assert(sizeof(Words)==sizeof(Row));
    Words row;
    std::memcpy(&row, input.data(), sizeof(row));
    if constexpr (Base==2) row = layer1<false,2>(row,q,bank,start);
    else row = layer0<false,32>(row,q,bank,start);
    Steps result;
    std::memcpy(result.parent.data(), &row, sizeof(row));
    if constexpr (Base==2) row = layer2<false,2>(row,q,bank,start);
    else row = layer1<false,32>(row,q,bank,start);
    std::memcpy(result.child.data(), &row, sizeof(row));
    return result;
}

template<class Bank>
std::unique_ptr<Bank> prepare(S q) {
    auto bank = std::make_unique<Bank>();
    make_roots(bank.get(),q);
    return bank;
}

struct Counts {
    int starts=0, rows=0, changed=0, damaged=0;
};

std::mt19937 rng(2026122219);

template<int Base>
void check(S q, const paired::Bank* reference, const parallel::Bank* independent,
           const separate::Bank* split, const upper::Bank* biased, folded::Bank* combined,
           Counts& counts) {
    for (int start=Base; start<2*Base; ++start) {
        ++counts.starts;
        for (int trial=0; trial<64; ++trial) {
            Row input = {INT32_MIN,INT32_MAX,0,-1,1,q,-q,q/2,-q/2,INT32_MIN+1,
                         1<<30,-(1<<30),q-1,1-q,INT32_MAX-1,0};
            if (trial>0 && trial<=16) {
                input.fill(0);
                input[trial-1] = 1;
            } else if (trial>16) {
                for (auto& x : input) x = S(rng());
            }
            const auto expected = apply<Base,paired::detail::ColumnWords>(input,q,reference,start);
            const auto direct = apply<Base,parallel::detail::ColumnWords>(input,q,independent,start);
            assert(expected.parent==direct.parent && expected.child==direct.child);
            Row intermediate = expected.parent;
            for (int i=0; i<16; ++i) {
                // Compare by the consuming child's plain arm, independent
                // of the producer's offset rule and its original root.
                const int half = Base==2 ? 2 : 4;
                const int group = i/(2*half);
                const bool reverse = Base==2 && (group&2);
                if (bool(i&half)==reverse) {
                    intermediate[i] = S(U(intermediate[i])*(U(q)-2u));
                    counts.changed += intermediate[i]!=expected.parent[i];
                }
            }
            const auto explicit_sum = apply<Base,separate::detail::ColumnWords>(input,q,split,start);
            const auto high = apply<Base,upper::detail::ColumnWords>(input,q,biased,start);
            const auto low = apply<Base,folded::detail::ColumnWords>(input,q,combined,start);
            for (const auto* test : {&explicit_sum,&high,&low}) {
                assert(test->parent==intermediate && test->child==expected.child);
            }
            if (trial==0) {
                // Corrupt one actual forward parent. Its child must change.
                const int i = start-Base;
                auto& slot = Base==2 ? combined->twins[i].a : combined->first[2+2*((Base-2)/15)+i];
                slot.value ^= 1;
                const auto bad = apply<Base,folded::detail::ColumnWords>(input,q,combined,start);
                slot.value ^= 1;
                assert(bad.child!=expected.child);
                ++counts.damaged;
            }
            ++counts.rows;
        }
    }
}
} // namespace

int main() {
    Counts counts;
    S q;
    while (std::cin>>q) {
        auto reference = prepare<paired::Bank>(q);
        auto independent = prepare<parallel::Bank>(q);
        auto split = prepare<separate::Bank>(q);
        auto biased = prepare<upper::Bank>(q);
        auto combined = prepare<folded::Bank>(q);
        check<2>(q,reference.get(),independent.get(),split.get(),biased.get(),combined.get(),counts);
        check<32>(q,reference.get(),independent.get(),split.get(),biased.get(),combined.get(),counts);
    }
    assert(counts.starts==64*34 && counts.rows==64*counts.starts);
    assert(counts.damaged==counts.starts && counts.changed>0);
    std::cout << "Starts, rows, changed parent words, checked child words, rejected roots "
              << counts.starts << " " << counts.rows << " " << counts.changed << " "
              << counts.rows*16*4 << " " << counts.damaged << "\n";
}
