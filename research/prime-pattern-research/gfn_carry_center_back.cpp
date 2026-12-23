#include <gfn_pair_transform.cuh>
#include <array>
#include <cassert>
#include <cstdio>
#include <cstring>
#include <memory>
#include <random>

namespace pt = pair_transform::detail;
using pair_transform::Bank;
using pair_transform::RootTwin;
using oriented::Root;
using oriented::S;
using oriented::I;
using Words = std::array<S,16>;

struct Caps {
    S q, first, plain32, weighted32, plain2, weighted2, old_second;
};
constexpr Caps caps[] = {
#include <bounds.h>
};

struct Counts {
    int tested = 0, previous = 0, changed = 0;
    int stale = 0, wrong_sign = 0;
};

S narrow(I value) {
    assert(std::abs(value) < (I(1)<<31));
    return S(value);
}

S product(I x, Root w, S q) {
    const I quotient = (narrow(x)*I(w.quotient)+(I(1)<<31))>>32;
    return narrow(x*w.value-quotient*q);
}

// Explicitly materialize each centered word, with all sums in signed 64 bits.
Words oracle(Words data, const RootTwin* row, S q, Counts& counts) {
    for (int depth=3; depth>=0; --depth) {
        const int half = 8>>depth;
        for (int group=0; group<(1<<depth); ++group) {
            const int slot = (1<<depth)+group;
            const auto pair = row[32*(slot/2)];
            const Root root = (slot&1) ? pair.b : pair.a;
            const bool swapped = group%2!=0;
            for (int start=2*group*half, i=start; i<start+half; ++i) {
                const I a = data[i], b = data[i+half];
                I sum = narrow(a+b);
                const I diff = (swapped || depth<2) ? a-b : b-a;
                if (depth%2) sum -= ((sum+(I(1)<<29))>>30)*q;
                else counts.stale += sum-q < INT32_MIN;
                const S weighted = product(diff,root,q);
                data[i] = swapped ? weighted : narrow(sum);
                data[i+half] = swapped ? narrow(sum) : weighted;
                if (depth==0) counts.wrong_sign += (2*I(weighted))%q != 0;
            }
        }
    }
    return data;
}

template<int Base>
void check(const Bank& bank, const Caps& cap, Counts& counts, std::mt19937& rng) {
    const S q = cap.q;
    const S limit = Base==32 ? cap.first : cap.plain32+cap.weighted32;
    const S old_limit = Base==32 ? cap.first : cap.old_second;
    const S plain = Base==32 ? cap.plain32 : cap.plain2;
    const S weighted = Base==32 ? cap.weighted32 : cap.weighted2;
    for (int r=0; r<Base; ++r) {
        const RootTwin* row = bank.stripe[1]+(Base==32 ? 256 : 0)+r;
        for (int test=0; test<64; ++test) {
            const S allowed = test%2 ? limit : std::min(limit,old_limit);
            Words data{};
            for (int i=0; i<16; i+=2) {
                const S a = test<8 ? ((test&4) ? 0 : allowed/2) : S(rng()%allowed);
                const S b = test<8 ? allowed-a : S(rng()%(allowed-a+1));
                data[i] = (test<8 ? test&1 : rng()&1) ? a : -a;
                data[i+1] = (test<8 ? test&2 : rng()&1) ? b : -b;
            }
            const Words expected = oracle(data,row,q,counts);
            pt::ColumnWords x;
            static_assert(sizeof(data)==sizeof(x));
            std::memcpy(&x,data.data(),sizeof(x));
            const auto actual = pt::stripe_run<true,Base>(x,row);
            assert(std::memcmp(&actual,expected.data(),sizeof(actual))==0);
            for (int i=0; i<16; ++i) {
                assert(std::abs(I(expected[i])) <= (i<8 ? plain : weighted));
                ++counts.tested;
            }
            if (allowed<=old_limit) {
                const auto reference = pt::column_run<true,4,Base>(x,q,&bank,Base+r);
                Words old;
                std::memcpy(old.data(),&reference,sizeof(old));
                for (int i=0; i<16; ++i) {
                    assert((I(expected[i])-old[i])%q==0);
                    counts.changed += expected[i]!=old[i];
                    ++counts.previous;
                }
            }
        }
    }
}

int main() {
    Counts counts;
    std::mt19937 rng(20261222);
    auto bank = std::make_unique<Bank>();
    for (const auto& cap: caps) {
        pt::make_roots(bank.get(),cap.q);
        check<32>(*bank,cap,counts,rng);
        check<2>(*bank,cap,counts,rng);
    }
    assert(counts.tested==11*34*64*16 && counts.previous>=counts.tested/2);
    assert(counts.changed>0 && counts.stale>0 && counts.wrong_sign>0);
    std::printf("signed %d, reference %d, changed %d, stale bias overflows %d, sign errors %d\n",
                counts.tested,counts.previous,counts.changed,counts.stale,counts.wrong_sign);
}
