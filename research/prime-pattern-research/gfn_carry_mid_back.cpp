#include "oracle.h"
#include "centered.cuh"
#include <cstdio>
#include <cstring>
#include <memory>

namespace old = pair_transform::detail;
namespace now = centered::detail;
using Panel = std::array<Lane,16>;
using Roots = std::array<Root,16>;

struct Counts {
    int roots = 0, words = 0, aliases = 0, stale = 0, wrong_sign = 0;
};

// Mark the actual scratch addresses. A row's sub-start is 16*row+lane/16.
void transpose(bool damaged) {
    now::TileWord scratch[1088]{};
    for (int lane=0; lane<256; ++lane) {
        Lane tags;
        for (int i=0; i<16; ++i) tags[i] = 16*lane+i;
        const int mask = damaged ? 0 : now::inverse_mask(lane/16);
        now::store_middle<16>(tags.data(),scratch,lane,mask);
    }
    for (int lane=0; lane<256; ++lane) {
        Lane tags;
        now::load_middle<256>(tags.data(),scratch,lane,0);
        const int logical = now::outer_lane(lane);
        for (int i=0; i<16; ++i) {
            const int mask = damaged ? 0 : (i&1)*8;
            assert(tags[i] == 256*i+16*(logical%16)+((logical/16)^mask));
            if (i&1) assert(((tags[i]^tags[i-1])&8) == (damaged ? 0 : 8));
        }
    }
}

template<int Base, int Depth=0>
void verify_roots(const Bank* bank, U q, const std::vector<U>& powers, Counts& counts) {
    assert((errors<Base,Depth,true>(bank,q,powers)==0));
    counts.roots += Base*(1<<Depth);
    if constexpr (Depth<3) verify_roots<Base,Depth+1>(bank,q,powers,counts);
}

template<int Base, int Depth=0>
void fetch(Roots& roots, const Bank* bank, int start) {
    const auto row = old::layer_roots<true,Base,Depth>(bank,start);
    std::copy_n(row.group,1<<Depth,roots.begin()+(1<<Depth));
    if constexpr (Depth<3) fetch<Base,Depth+1>(roots,bank,start);
}

S narrow(I x) {
    assert(std::abs(x) < I(1)<<31);
    return S(x);
}

// Materialize both outputs before the next layer. Only the terminal supplies bias.
Lane oracle(Lane x, const Roots& roots, S q, bool terminal, Counts& counts) {
    for (int depth=3; depth>=0; --depth) {
        const int half = 8>>depth;
        for (int group=0; group<(1<<depth); ++group) {
            const auto root = roots[(1<<depth)+group];
            const bool swap = group&1;
            for (int j=0; j<half; ++j) {
                const int i = group*2*half+j;
                const I a = x[i], b = x[i+half];
                I sum = narrow(a+b-((terminal && depth==3) ? q : 0));
                const I diff = narrow((swap || depth<2) ? a-b : b-a);
                if (depth&1) sum -= ((sum+(I(1)<<29))>>30)*q;
                else counts.stale += sum-q < INT32_MIN;
                const I quotient = (diff*root.quotient+(I(1)<<31))>>32;
                const S product = narrow(diff*root.value-quotient*q);
                if (depth==0) counts.wrong_sign += 2*I(product)%q!=0;
                x[i] = swap ? product : narrow(sum);
                x[i+half] = swap ? narrow(sum) : product;
            }
        }
    }
    return x;
}

template<int Base>
void compare(Lane& a, Lane& b, const Bank* baseline, const centered::Bank* trial,
             int start, S q, Counts& counts) {
    Roots roots;
    fetch<Base>(roots,baseline,start);
    const Lane expected = oracle(b,roots,q,Base==8192,counts);
    old::run<true,4,Base>(a.data(),q,baseline,start);
    now::run<true,4,Base>(b.data(),q,trial,start);
    assert(b==expected);
    for (int i=0; i<16; ++i) {
        assert((I(a[i])-b[i])%q==0);
        counts.aliases += a[i]!=b[i];
        ++counts.words;
    }
}

int main() {
    transpose(false);
    transpose(true);
    Counts counts;
    std::mt19937 rng(20261223);
    auto baseline = std::make_unique<Bank>();
    auto trial = std::make_unique<centered::Bank>();
    for (U field : primes) {
        const S q = S(field);
        old::make_roots(baseline.get(),q);
        static_assert(sizeof(*trial)==sizeof(*baseline));
        std::memcpy(trial.get(),baseline.get(),sizeof(*trial));
        const auto powers = natural_roots(field);
        verify_roots<8192>(baseline.get(),field,powers,counts);
        verify_roots<512>(baseline.get(),field,powers,counts);
        const S lo = -((q+3)/4), hi = q-lo;
        const S edges[] = {lo,lo,lo,hi,hi,hi,hi,lo,lo+1,hi-1,-1,1,0,q,hi-1,lo+1};
        for (int row=512; row<1024; ++row) {
            for (int test=0; test<2; ++test) {
                Panel a, b;
                for (int k=0; k<16; ++k) {
                    for (int i=0; i<16; ++i)
                        a[k][i] = test ? lo+S(rng()%(hi-lo+1)) : edges[(i+k+row)%16];
                    b[k] = a[k];
                    compare<8192>(a[k],b[k],baseline.get(),trial.get(),16*row+k,q,counts);
                }
                for (int j=0; j<16; ++j) {
                    Lane before, after;
                    for (int k=0; k<16; ++k) {
                        const int slot = j^((k&1)*8);
                        before[k] = a[k][slot];
                        after[k] = b[k][slot];
                    }
                    compare<512>(before,after,baseline.get(),trial.get(),row,q,counts);
                }
            }
        }
    }
    assert(counts.roots==11*(8192+512)*15 && counts.words==11*8192*2*2*16);
    assert(counts.aliases>0 && counts.stale>0 && counts.wrong_sign>0);
    std::printf("Roots %d, signed and modular words %d, aliases %d, stale underflows %d, sign errors %d\n",
                counts.roots,counts.words,counts.aliases,counts.stale,counts.wrong_sign);
}
