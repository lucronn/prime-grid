// Compare actual four-layer register runs modulo each prime, and individual
// reflected splits against signed floor division without word arithmetic.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <memory>
#include <random>
#include "skipped.cuh"
#include "shift.cuh"
#include "product.cuh"
#include "exact.cuh"
#include "rounded.cuh"
#include "shared.cuh"

namespace {
using I = int64_t;
using S = int32_t;
using U = uint32_t;
using Row = std::array<S,16>;
constexpr I R = I(1)<<32;
constexpr S K = 1<<30;
constexpr int deep = 1<<17;
std::mt19937_64 rng(20261222017ULL);
int words, probes, half_ties, damaged;
int inverse_words, signed_changes, opposite_ties;

I floor_div(I a, I b) {
    return a/b-(a%b<0);
}

int sign(int r) {
    return (r&10)==2 ? -1 : 1;
}

void probe(S a, S b, oriented::Root root, S q) {
    const I x = a-q*floor_div(a,K);
    const I t = I(b)*root.quotient;
    const I y = I(b)*root.value-q*floor_div(t,R);
    if (U(t)==R/2) ++half_ties;
    const I d = x-y, reflected = q-x-y;
    assert(std::abs(d)<R/2 && std::abs(reflected)<R/2);
    for (bool reverse : {false,true}) {
        S u = reverse ? b : a;
        S v = reverse ? a : b;
        S m=u, n=v, g=u, k=v;
        shift::detail::split(u,v,root,q,-q,reverse,false);
        product::detail::split(m,n,root,q,-q,reverse,false);
        shared::detail::split(g,k,root,q,-q,reverse,false);
        assert(m==u && n==v);
        assert(g==-u && k==-v);
        assert((reverse ? u : v)==d);
        assert((reverse ? v : u)==reflected);
        const U z = U(I(q/2)-x);
        assert(U(z+z+U(d))!=U(reflected));
        ++probes;
    }
}

using Bank = skipped::Bank;
static_assert(sizeof(Bank)==sizeof(shift::Bank) && sizeof(Bank)==sizeof(product::Bank));

template<int Base>
void inverse_runs(S q, const Bank* baseline, const exact::Bank* first, const rounded::Bank* second) {
    const S low = Base==8192 ? -q/4 : 1-K;
    const S high = Base==8192 ? q+q/4 : K-1;
    for (int start=Base; start<2*Base; ++start) {
        const auto root = skipped::detail::layer_roots<true,Base,0>(baseline,start).group[0];
        const U t = U(root.quotient);
        assert(t);
        const S tie = S(U(R/2)/(t & (0u-t)));
        assert(U(tie)*t==U(R/2));
        const S delta = tie==INT32_MIN ? 0 : tie;
        if (delta) {
            const S expected = oriented::times(-delta,root,q);
            const S corrected = S(exact::detail::accumulate<true>(0,delta,root,q,-q));
            const S nearby = S(rounded::detail::accumulate<true>(0,delta,root,q,-q));
            assert(expected==corrected && I(nearby)-corrected==q);
            ++opposite_ties;
        }
        for (int trial=0; trial<3; ++trial) {
            Row input = {low,high,high,low,-1,0,low+1,high-1,high,low,0,1,low,high,high,low};
            if (trial==1) {
                for (S& x : input) x = S(low+I(rng()%(I(high)-low+1)));
            }
            if (trial==2) {
                input.fill(0);
                input[0]=1;
            }
            skipped::detail::ColumnWords a;
            exact::detail::ColumnWords b;
            rounded::detail::ColumnWords c;
            static_assert(sizeof(a)==sizeof(input) && sizeof(b)==sizeof(a) && sizeof(c)==sizeof(a));
            std::memcpy(&a,input.data(),sizeof(a));
            std::memcpy(&b,input.data(),sizeof(b));
            std::memcpy(&c,input.data(),sizeof(c));
            a = skipped::detail::column_run<true,4,Base>(a,q,baseline,start);
            b = exact::detail::column_run<true,4,Base>(b,q,first,start);
            c = rounded::detail::column_run<true,4,Base>(c,q,second,start);
            assert(std::memcmp(&a,&b,sizeof(a))==0);
            Row expected, actual;
            std::memcpy(expected.data(),&a,sizeof(a));
            std::memcpy(actual.data(),&c,sizeof(c));
            for (int i=0; i<16; ++i) {
                assert((I(actual[i])-expected[i])%q==0);
                signed_changes += actual[i]!=expected[i];
                ++inverse_words;
            }
        }
    }
}

template<int Base>
void runs(S q, const Bank* baseline, const shift::Bank* first, const product::Bank* second,
          const shared::Bank* common) {
    constexpr S cap = 2141433635;
    for (int start=Base; start<2*Base; ++start) {
        const auto root = skipped::detail::layer_roots<false,Base,0>(baseline,start).group[0];
        for (S a : {INT32_MIN,INT32_MAX,-K-1,-K,-K+1,-1,0,1,K-1,K,K+1}) {
            probe(a, S(rng()), root, q);
        }
        const U t = U(root.quotient);
        assert(t);
        probe(0, S(U(R/2)/(t & (0u-t))), root, q);
        probe(1, 0, root, q);
        for (int trial=0; trial<3; ++trial) {
            Row input = {};
            if (trial==0) input = {cap,-cap,0,1,-1,K,-K,K+1,-K-1,cap,cap,-cap,K-1,-K+1,0,-1};
            if (trial==1) {
                for (S& x : input) x = S(I(rng()%(2*I(cap)+1))-cap);
            }
            if (trial==2) input[0]=1;

            skipped::detail::ColumnWords a;
            shift::detail::ColumnWords b;
            product::detail::ColumnWords c;
            shared::detail::ColumnWords both;
            static_assert(sizeof(both)==sizeof(input));
            static_assert(sizeof(a)==sizeof(input) && sizeof(b)==sizeof(a) && sizeof(c)==sizeof(a));
            std::memcpy(&a,input.data(),sizeof(a));
            std::memcpy(&b,input.data(),sizeof(b));
            std::memcpy(&c,input.data(),sizeof(c));
            std::memcpy(&both,input.data(),sizeof(both));
            a = skipped::detail::column_run<false,4,Base>(a,q,baseline,start);
            b = shift::detail::column_run<false,4,Base>(b,q,first,start);
            c = product::detail::column_run<false,4,Base>(c,q,second,start);
            both = shared::detail::column_run<false,4,Base>(both,q,common,start);
            assert(std::memcmp(&b,&c,sizeof(b))==0);
            Row expected, actual, alternative;
            std::memcpy(expected.data(),&a,sizeof(a));
            std::memcpy(actual.data(),&b,sizeof(b));
            std::memcpy(alternative.data(),&both,sizeof(both));
            for (int i=0; i<16; ++i) {
                assert((I(actual[i])-sign(i)*I(expected[i]))%q==0);
                assert((I(actual[i])-alternative[i])%q==0);
                ++words;
            }
            if (trial==2) {
                assert((I(actual[2])-expected[2])%q!=0);
                ++damaged;
            }
        }
    }
}

void double_tie(const exact::Bank* first, const rounded::Bank* second, S q) {
    exact::detail::ColumnWords a{};
    rounded::detail::ColumnWords b{};
    a.r0=569983528;
    a.r4=536870912;
    a.r8=14;
    a.r12=268435456;
    std::memcpy(&b,&a,sizeof(b));
    a = exact::detail::column_run<true,4,512>(a,q,first,522);
    b = rounded::detail::column_run<true,4,512>(b,q,second,522);
    assert(a.r0==1073925339 && b.r0==-1096626983 && I(a.r0)-b.r0==2*I(q));
    std::cout<<"Two ties "<<a.r0<<" "<<b.r0<<"\n";
}

void terminal_tie(const Bank* bank, S q) {
    const int start = deep+11264;
    Row x = {542638074,542638080,542638080,542638080,536870912,
             -542616232,-542616232,-542616232};
    Row other = x;
    for (S& v : other) v = -v;
    skipped::detail::terminal(x.data(),q,bank,start);
    skipped::detail::terminal(other.data(),q,bank,start);
    assert(x[0]==1081931154 && other[0]==-3345007);
    for (int i=0; i<16; ++i) assert((I(x[i])-other[i])%q==0);
    std::cout<<"Half-tie representatives "<<x[0]<<" "<<other[0]<<"\n";
}
} // namespace

int main() {
    auto original = std::make_unique<Bank>();
    auto first = std::make_unique<shift::Bank>();
    auto second = std::make_unique<product::Bank>();
    auto corrected = std::make_unique<exact::Bank>();
    auto nearby = std::make_unique<rounded::Bank>();
    auto common = std::make_unique<shared::Bank>();
    static_assert(sizeof(shared::Bank)==sizeof(Bank));
    static_assert(sizeof(exact::Bank)==sizeof(Bank) && sizeof(rounded::Bank)==sizeof(Bank));
    int fields = 0, negative = 0;
    for (int i=0; i<deep; ++i) {
        int s=1;
        for (int d=0; d<16; d+=4) s*=sign((i>>d)&15);
        negative += s<0;
    }
    assert(negative==61440);
    S q;
    while (std::cin>>q) {
        ++fields;
        skipped::detail::make_roots(original.get(),q);
        std::memcpy(first.get(),original.get(),sizeof(Bank));
        std::memcpy(second.get(),original.get(),sizeof(Bank));
        std::memcpy(common.get(),original.get(),sizeof(Bank));
        runs<2>(q,original.get(),first.get(),second.get(),common.get());
        runs<32>(q,original.get(),first.get(),second.get(),common.get());
        runs<512>(q,original.get(),first.get(),second.get(),common.get());
        runs<8192>(q,original.get(),first.get(),second.get(),common.get());
        std::memcpy(corrected.get(),original.get(),sizeof(Bank));
        std::memcpy(nearby.get(),original.get(),sizeof(Bank));
        if (q==1085276161) {
            terminal_tie(original.get(),q);
            double_tie(corrected.get(),nearby.get(),q);
        }
        inverse_runs<2>(q,original.get(),corrected.get(),nearby.get());
        inverse_runs<32>(q,original.get(),corrected.get(),nearby.get());
        inverse_runs<512>(q,original.get(),corrected.get(),nearby.get());
        inverse_runs<8192>(q,original.get(),corrected.get(),nearby.get());
    }
    assert(fields==64 && damaged==64*8738 && half_ties>=damaged);
    assert(inverse_words==words && opposite_ties>0);
    std::cout<<"Inverse words, signed changes, opposite ties "<<inverse_words<<" "<<signed_changes<<" "<<opposite_ties<<"\n";
    std::cout<<"Fields, probes, half ties, output words, damaged signs, negated selectors "
             <<fields<<" "<<probes<<" "<<half_ties<<" "<<words<<" "<<damaged<<" "<<negative<<"\n";
}
