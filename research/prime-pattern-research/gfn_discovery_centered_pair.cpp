// Independent scalar replay of each physical run of signed butterflies.
#include <array>
#include <cassert>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <memory>
#include <random>
#include <type_traits>
#include <utility>
#include <vector>
#include "reference.cuh"
#include "folded.cuh"
#include "parallel.cuh"
#include "skipped.cuh"

namespace {
using I = int64_t;
using S = int32_t;
using U = uint32_t;
using Row = std::array<S,16>;
constexpr I radix = I(1)<<32;
constexpr int deep = 1<<17;

S word(I x) {
    const I low = U(x);
    return S(low >= radix/2 ? low-radix : low);
}

// Integer division truncates toward zero. Move negative remainders
// strictly below a half down one unit, leaving negative ties alone.
I nearest(I x, I d) {
    const I twice = 2*(x%d);
    return x/d+(twice>=d)-(twice < -d);
}

I power(I x, int exponent, S q) {
    I result = 1;
    while (exponent) {
        if (exponent&1) result = result*x%q;
        x = x*x%q;
        exponent >>= 1;
    }
    return result;
}

// Enumerate consecutive odd exponents independently of the bank layout.
std::vector<S> roots(S q) {
    int seed = 2;
    while (power(seed,q/2,q)!=q-1) ++seed;
    std::vector<S> table(deep);
    for (int n=1; n<deep; n*=2) {
        I w = power(seed,(q-1)/(4*n),q);
        const I step = w*w%q;
        for (int k=0; k<n; ++k, w=w*step%q) {
            int slot = 1;
            for (int bit=1; bit<n; bit*=2) slot = 2*slot+bool(bit&k);
            table[slot] = S(w>q/2 ? w-q : w);
        }
    }
    return table;
}

struct Banks {
    std::unique_ptr<reference::Bank> original = std::make_unique<reference::Bank>();
    std::unique_ptr<folded::Bank> sums = std::make_unique<folded::Bank>();
    std::unique_ptr<parallel::Bank> products = std::make_unique<parallel::Bank>();
    std::unique_ptr<skipped::Bank> partial = std::make_unique<skipped::Bank>();
};

using Weights = std::array<oriented::Root,16>;
struct Counts {
    int roots = 0, starts = 0, words = 0, ties = 0, reversed = 0, bias = 0, identical = 0;
};

template<bool Inverse, int Base, int Depth>
void check_roots(const Banks& banks, const std::vector<S>& table, int start,
                 S q, Weights& weights, Counts& counts) {
    const auto original = reference::detail::layer_roots<Inverse,Base,Depth>(banks.original.get(),start);
    const auto sums = folded::detail::layer_roots<Inverse,Base,Depth>(banks.sums.get(),start);
    const auto products = parallel::detail::layer_roots<Inverse,Base,Depth>(banks.products.get(),start);
    constexpr int width = 1<<Depth;
    constexpr int n = Base*width;
    for (int g=0; g<width; ++g) {
        const int j = (start-Base)*width+g;
        S w = table[n+j];
        const S reflected = table[2*n-1-j];
        assert((I(w)*reflected+1)%q==0);
        // The first two layers pre-exchange the inputs. Later layers
        // use the negative reciprocal and compensate in the butterfly.
        if (Base!=1 && (Inverse ? !(j&1) : bool(j&2)))
            w = Depth<2 ? -reflected : reflected;
        const S t = S(nearest(radix*w,q));
        assert(original.group[g].value==w && original.group[g].quotient==t);
        assert(sums.group[g].value==w && sums.group[g].quotient==t);
        assert(U(products.group[g].value)*U(q)==U(w) && products.group[g].quotient==t);
        weights[width+g] = {w,t};
        ++counts.roots;
    }
}

template<bool Inverse, int Base>
Row scalar(Row x, const Weights& weights, S q, bool damage=false) {
    constexpr int levels = Base==1 ? 1 : 4;
    for (int stage=0; stage<levels; ++stage) {
        const int depth = Inverse ? levels-1-stage : stage;
        const int half = 8>>depth;
        for (int group=0; group<(1<<depth); ++group) {
            const auto root = weights[(1<<depth)+group];
            auto weighted = [&](I y) {
                return y*root.value-q*nearest(y*root.quotient,radix);
            };
            auto fold = [&](I a) { return a-q*nearest(4*a,radix); };
            for (int k=0; k<half; ++k) {
                const int i = 2*group*half+k, j = i+half;
                I a=x[i], b=x[j];
                if constexpr (Inverse) {
                    const bool swap = depth>0 && (group&1);
                    const bool direct = Base!=1 && depth<2;
                    const bool biased = (Base==8192 && depth==3) || (damage && depth==0);
                    const S sum = word(a+b-(biased ? q : 0));
                    const S delta = word(direct || swap ? a-b : b-a);
                    const I plain = Base==1 || (depth&1) ? fold(sum) : sum;
                    x[swap ? j : i] = word(plain);
                    x[swap ? i : j] = word(weighted(delta));
                } else {
                    const bool reverse = (group&2) && !(damage && depth==3 && group==2);
                    if (reverse) std::swap(a,b);
                    const I plain = Base==1 || (depth&1) ? a : fold(a);
                    const I product = weighted(b);
                    x[i] = word(reverse ? plain-product : plain+product);
                    x[j] = word(reverse ? -plain-product : plain-product);
                }
            }
        }
    }
    return x;
}

template<bool Inverse, int Base>
void check(const Banks& banks, const std::vector<S>& table, S q,
           std::mt19937_64& rng, Counts& counts) {
    constexpr int levels = Base==1 ? 1 : 4;
    constexpr S edge = 1<<29;
    static constexpr Row edges = {edge,-edge,3*edge,-3*edge,edge-1,-edge+1,3*edge+1,-3*edge-1,
                                  INT32_MAX,INT32_MIN,0,1,-1,edge+1,-edge-1,3*edge-1};
    for (int start=Base; start<2*Base; ++start) {
        Weights weights{};
        check_roots<Inverse,Base,0>(banks,table,start,q,weights,counts);
        if constexpr (levels==4) {
            check_roots<Inverse,Base,1>(banks,table,start,q,weights,counts);
            check_roots<Inverse,Base,2>(banks,table,start,q,weights,counts);
            check_roots<Inverse,Base,3>(banks,table,start,q,weights,counts);
        }
        ++counts.starts;
        // Both biased layouts use signed sums. Exercise the original entry
        // contract here, then use all 32-bit patterns in the wrapping probes.
        const S hi = Inverse ? (Base==8192 ? q+q/4 : (1<<30)-1) : (Base==1 ? q : 2141433635);
        const S lo = Inverse && Base==8192 ? -q/4 : -hi;
        const S boundary[] = {lo,hi,hi,lo,-1,0,lo+1,hi-1};
        for (int trial=0; trial<2; ++trial) {
            Row input;
            for (int i=0; i<16; ++i) {
                input[i] = trial ? std::uniform_int_distribution<S>(lo,hi)(rng)
                                 : boundary[(i+start)%8];
            }
            reference::detail::ColumnWords original;
            skipped::detail::ColumnWords partial;
            static_assert(sizeof(original)==sizeof(Row) && sizeof(partial)==sizeof(Row));
            std::memcpy(&original,input.data(),sizeof(original));
            std::memcpy(&partial,input.data(),sizeof(partial));
            original = reference::detail::column_run<Inverse,levels,Base>(
                original,q,banks.original.get(),start);
            partial = skipped::detail::column_run<Inverse,levels,Base>(
                partial,q,banks.partial.get(),start);
            assert(std::memcmp(&original,&partial,sizeof(Row))==0);
            counts.identical += 16;
        }
        const int trials = levels==4 && start==Base ? 3 : 2;
        for (int trial=0; trial<trials; ++trial) {
            Row input{};
            if (trial==0) {
                for (int k=0; k<16; ++k) input[k] = edges[(start+k)&15];
                // Force an exact half tie at the first weighted product.
                const U t = U(weights[Inverse ? 1<<(levels-1) : 1].quotient);
                assert(t!=0);
                const U half = U(radix/2);
                const U y = half/(t & (0u-t));
                assert(t*y==half);
                input[Inverse && levels==4 ? 1 : 8] = word(y);
                if constexpr (Inverse) input[0] = 0;
                ++counts.ties;
            } else if (trial==1) {
                for (S& x : input) x = word(U(rng()));
            } else {
                input[4] = 1;
            }
            const Row expected = scalar<Inverse,Base>(input,weights,q);
            folded::detail::ColumnWords f;
            parallel::detail::ColumnWords p;
            static_assert(sizeof(f)==sizeof(Row) && sizeof(p)==sizeof(Row));
            std::memcpy(&f,input.data(),sizeof(f));
            std::memcpy(&p,input.data(),sizeof(p));
            f = folded::detail::column_run<Inverse,levels,Base>(f,q,banks.sums.get(),start);
            p = parallel::detail::column_run<Inverse,levels,Base>(p,q,banks.products.get(),start);
            assert(std::memcmp(&f,expected.data(),sizeof(f))==0);
            assert(std::memcmp(&p,expected.data(),sizeof(p))==0);
            counts.words += 16;
            if (trial==2) {
                const auto damaged = scalar<Inverse,Base>(input,weights,q,true);
                assert(std::memcmp(&f,damaged.data(),sizeof(f))!=0);
                assert(std::memcmp(&p,damaged.data(),sizeof(p))!=0);
                if (Inverse) ++counts.bias;
                else ++counts.reversed;
            }
        }
    }
}
} // namespace

int main() {
    std::mt19937_64 rng(20261222001ULL);
    Banks banks;
    Counts counts;
    S q;
    int fields = 0;
    while (std::cin>>q) {
        ++fields;
        const auto table = roots(q);
        reference::detail::make_roots(banks.original.get(),q);
        folded::detail::make_roots(banks.sums.get(),q);
        parallel::detail::make_roots(banks.products.get(),q);
        skipped::detail::make_roots(banks.partial.get(),q);
        // Construct a true half tie even when the unit's quotient is odd.
        U r = 1;
        auto root = oriented::encode(r,q);
        while (root.quotient&1) root = oriented::encode(++r,q);
        const U t = U(root.quotient);
        const S tie = S(U(radix/2)/(t & (0u-t)));
        S a = tie, b = 0;
        skipped::detail::split(a,b,root,q,-q,true,true);
        assert(a==b && a==-oriented::times(tie,root,q) && a!=oriented::times(-tie,root,q));
        const auto run = [&](auto base) {
            check<false,decltype(base)::value>(banks,table,q,rng,counts);
            check<true,decltype(base)::value>(banks,table,q,rng,counts);
        };
        run(std::integral_constant<int,1>{});
        run(std::integral_constant<int,2>{});
        run(std::integral_constant<int,32>{});
        run(std::integral_constant<int,512>{});
        run(std::integral_constant<int,8192>{});
    }
    assert(fields==64 && counts.roots==2*fields*(deep-1));
    assert(counts.starts==2*fields*8739 && counts.ties==counts.starts);
    assert(counts.reversed==4*fields && counts.bias==4*fields);
    assert(counts.words==32*counts.starts+16*(counts.reversed+counts.bias));
    assert(counts.identical==32*counts.starts);
    std::cout << "Bit-identical skipped outputs and reversed tie controls "
              << counts.identical << " " << fields << "\n";
    std::cout << "Fields, oriented roots, runs, words per mode, ties, reversed and stale bias controls "
              << fields << " " << counts.roots << " " << counts.starts << " " << counts.words
              << " " << counts.ties << " " << counts.reversed << " " << counts.bias << "\n";
}
