// Full signed DIF / DIT comparison with the canonical CPU square.
#include "gfn_oriented.cuh"
#include "gfn_dither_ntt.h"
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <random>

namespace {
using namespace oriented;
using dither_ntt::detail::power;
constexpr int level = 21;
constexpr U half = n/2;

// One table in bit-reversed order. A node and its mirror multiply to -1.
std::vector<Root> table(U q) {
    const U root = dither_ntt::detail::root_of_order(n,q);
    std::vector<U> powers(half);
    powers[0] = 1;
    for (U span=1; span<half; span*=2) {
        const W step = power(root,half/(2*span),q);
        for (U i=0; i<span; ++i) powers[span+i] = U(step*powers[i]%q);
    }
    std::vector<Root> encoded(half);
    for (U i=0; i<half; ++i) encoded[i] = encode(powers[i],q);
    return encoded;
}

template<bool Reverse>
void forward_batch(S* x, Root w, S q, U distance) {
    for (U i=0; i<distance; ++i) forward<Reverse>(x[i],x[i+distance],w,q);
}

template<bool Swap>
void inverse_batch(S* x, Root w, S q, U distance) {
    for (U i=0; i<distance; ++i) inverse<Swap>(x[i],x[i+distance],w,q);
}

template<bool Reverse>
void last_pair(S* x, Root w, S q) {
    terminal<Reverse,false>(x[0],x[1],w,q);
    terminal<Reverse,true>(x[2],x[3],w,q);
}

void square(std::vector<S>& x, S q, const std::vector<Root>& w) {
    for (U groups=1; groups<half; groups*=2) {
        const U distance = half/groups;
        for (U j=0; j<groups; ++j) {
            S* data = x.data()+2*j*distance;
            if (j&2) forward_batch<true>(data,w[2*groups-1-j],q,distance);
            else forward_batch<false>(data,w[groups+j],q,distance);
        }
    }
    for (U j=0; j<half/2; ++j) {
        S* data = x.data()+4*j;
        if (j&1) last_pair<true>(data,w[half-1-j],q);
        else last_pair<false>(data,w[half/2+j],q);
    }
    for (U groups=half/2; groups; groups/=2) {
        const U distance = half/groups;
        for (U j=0; j<groups; ++j) {
            S* data = x.data()+2*j*distance;
            if (j&1) inverse_batch<true>(data,w[groups+j],q,distance);
            else inverse_batch<false>(data,w[2*groups-1-j],q,distance);
        }
    }
}

void edges(S q, const std::vector<Root>& w) {
    const S limit = S(7*I(q)/4);
    const std::array<S,11> edge{-limit,-q,-q/2,-q/4,-1,0,1,q/4,q/2,q,limit};
    for (U k=1; k<half; k+=4093) {
        for (S u : edge) for (S v : edge) {
            S a = u, b = v;
            forward<true>(a,b,w[k],q);
            assert(std::abs(a)<=limit && std::abs(b)<=limit);
            a = u;
            b = v;
            forward<false>(a,b,w[k],q);
            assert(std::abs(a)<=limit && std::abs(b)<=limit);
            S c = u, d = v;
            terminal<true,true>(c,d,w[k],q);
            terminal<true,false>(a,b,w[k],q);
            assert(std::abs(a)+I(std::abs(c))<=limit);
            assert(std::abs(b)+I(std::abs(d))<=limit);
            inverse<false>(a,c,w[k],q);
            inverse<true>(b,d,w[k],q);
            assert(std::abs(a)<=q && 4*I(std::abs(c))<=3*I(q));
            assert(std::abs(d)<=q && 4*I(std::abs(b))<=3*I(q));
        }
    }
}
} // namespace

int main() {
    std::mt19937 rng(202612215);
    std::vector<U> source(n);
    std::vector<S> output(n);
    for (U q : primes) {
        std::cout << q << ' ';
        const auto w = table(q);
        edges(S(q),w);
        const W scale = W(half)*power(U((W(1)<<32)%q),q-2,q)%q;
        for (U i=0; i<n; ++i) {
            source[i] = i%32 == 0 ? 0 : i%32 == 1 ? q-1 : U(rng()%q);
            output[i] = S(source[i]);
        }
        square(output,S(q),w);
        dither_ntt::square(source.data(),q,level);
        for (U i=0; i<n; ++i) {
            const S value = output[i];
            assert(-S(q)<=value && value<S(q));
            const U canonical = value<0 ? U(value)+q : U(value);
            if (canonical != scale*source[i]%q) {
                std::cerr << "Mismatch at " << q << ' ' << i << '\n';
                return 1;
            }
        }
    }
    std::cout << '\n' << n*std::size(primes) << " full-size outputs matched\n";
}
