#include <gfn_pair_transform.cuh>
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdio>
#include <memory>
#include <random>

using oriented::I;
using oriented::S;
using oriented::U;
using pair_transform::Bank;
using pair_transform::deep;
using Words = std::array<S,16>;
constexpr I R = I(1)<<32;
constexpr I K = R/4;
constexpr I bias = K/2;

// Independent floor division, including negative ties.
I floor_div(I x, I y) {
    return x/y - (x%y < 0);
}

I centered(I x, I q) {
    return x-q*floor_div(x+bias,K);
}

I product(I x, I t, I q, bool rounded=true) {
    const I w = floor_div(t*q+R/2,R);
    return x*w-q*floor_div(x*t+(rounded ? R/2 : 0),R);
}

// Expand all ordered products. The generated octet doubles its off-diagonals
// and puts the twiddle on the larger input index for every wrapped term.
void octet(I* x, I t, I q, int sign) {
    I wrapped[8]{}, accum[8]{};
    for (int i=0; i<8; ++i) {
        x[i] = centered(x[i],q);
        if (i>=4) wrapped[i] = product(sign*x[i],t,q);
    }
    for (int i=0; i<8; ++i) {
        for (int j=0; j<8; ++j) {
            if (i+j<8) accum[i+j] += x[i]*x[j];
            else accum[i+j-8] += x[std::min(i,j)]*wrapped[std::max(i,j)];
        }
    }
    for (int i=0; i<8; ++i) {
        I correction = U(accum[i])*(2u-U(q));
        if (correction >= R/2) correction -= R;
        const I numerator = accum[i]-correction*q;
        assert(numerator%R == 0);
        x[i] = numerator/R;
        assert(std::abs(x[i])<=1245826610);
    }
}

void check(const Words& input, const Bank& bank, I q, int start) {
    I x[16];
    std::copy(input.begin(),input.end(),x);
    octet(x,bank.tail[start],q,1);
    octet(x+8,bank.tail[start],q,-1);
    I sum = 0, delta = 0;
    if (q>=1091043329) {
        for (int base : {0,8}) {
            I running = 0;
            for (int i=base; i<base+8; ++i) {
                running = centered(running+x[i],q);
                x[i] = running;
            }
        }
        const auto ratios = bank.correction[start-deep];
        const I left = product(x[7],ratios.plus,q);
        const I right = product(x[15],ratios.minus,q);
        sum = centered(left+right,q);
        delta = centered(left-right,q);
    } else {
        for (int i=8; i<16; ++i) x[i] = centered(x[i],q);
    }
    Words actual = input;
    pair_transform::detail::terminal(actual.data(),S(q),&bank,start);
    for (int i=0; i<8; ++i) {
        const I a = x[i]+x[i+8]+sum;
        const I b = x[i]-x[i+8]+delta;
        assert(actual[i] == a-q*floor_div(a,K));
        assert(actual[i+8] == product(b,bank.back[start-deep],q,false));
    }
}

void boundaries(const Bank& bank, S q) {
    namespace impl = pair_transform::detail;
    if (q==1085276161) {
        S a = 527612781, b = 398, c = 512, d = 0;
        const auto row = bank.stripe[0];
        impl::stripe_pair<false,2,0,0>(a,c,q,-q,row[0].b);
        impl::stripe_pair<false,2,0,0>(b,d,q,-q,row[0].b);
        impl::stripe_pair<false,2,1,0>(a,b,q,-q,row[32].a);
        assert(a==3*bias && impl::half_fold(a,-q)==-559939586);
        const S shifted = S(U(a)+U(bias));
        assert(S(U(a)-U(shifted>>30)*U(q))==-513802238);
    }
    constexpr I raw = 1245826610;
    constexpr I values[] = {-raw,-bias-1,-bias,-bias+1,bias-1,bias,bias+1,raw};
    for (int j=0; j<8; ++j) {
        S biased[8];
        I exact[8];
        I prefix = 0;
        for (int i=0; i<8; ++i) {
            const I x = values[(i+j)%8];
            biased[i] = S(x+bias);
            if (i==0 || q<1091043329) {
                biased[i] = impl::fold(biased[i],-q);
                assert(biased[i]-bias == centered(x,q));
            }
            prefix = centered(prefix+x,q);
            exact[i] = prefix;
        }
        if (q>=1091043329) {
            impl::prefix<true>(biased,bank.correction[0].minus,q,-q);
            for (int i=0; i<8; ++i) assert(biased[i]==exact[i]);
        }
    }
}

int main() {
    auto bank = std::make_unique<Bank>();
    std::mt19937 random(20261221);
    constexpr I edge[] = {-R/2, -3*bias-1, -3*bias, -3*bias+1,
                          -bias-1, -bias, -bias+1, -1, 0, 1,
                          bias-1, bias, bias+1, 3*bias-1, 3*bias, R/2-1};
    int calls = 0;
    for (U q : oriented::primes) {
        pair_transform::detail::make_roots(bank.get(),q);
        boundaries(*bank,S(q));
        for (int start=deep; start<2*deep; ++start) {
            Words input;
            for (int i=0; i<16; ++i)
                input[i] = start%2 ? S(random()) : S(edge[(start/2+i)%16]);
            check(input,*bank,q,start);
            ++calls;
        }
    }
    assert(calls == 11*deep);
    std::printf("Exact signed terminal words %d across %d starts\n", 16*calls,calls);
}
