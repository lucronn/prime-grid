// Complete scheduled square followed by a standalone square and a checked restart.
#include <algorithm>
#include <cassert>
#include <iostream>
#include "tiled.hpp"
#include "gfn_discovery_parity_oracle.h"
#include "gfn_discovery_parity_restart.h"

namespace {
namespace ref = parity_oracle;
using ref::I;
using ref::Wide;
static_assert(ref::n==length);
#include "parity_schedule.h"

void check_sparse(const Image& image, const Bits& bits, int wrap) {
    mpz_class last = 484*wrap-9;
    for (int j=0; j<5; ++j) last *= static_cast<long>(ref::prime[j]);
    assert(bits.front()==wrap && bits.back()==1);
    assert(std::all_of(bits.begin()+1,bits.end()-1,[](auto x){return x==0;}));
    for (int j=0; j<fields; ++j) {
        const I q = ref::prime[j], scale = ref::scale[j];
        const auto first = image.begin()+j*length;
        const I low = S(*first), high = S(first[length-1]);
        const I residue = I(mpz_fdiv_ui(last.get_mpz_t(),q));
        assert(std::abs(low)<q && (low-wrap*scale)%q==0);
        assert(std::abs(high)<q && (high-residue*scale)%q==0);
        assert(std::all_of(first+1,first+length-1,[](auto x){return x==0;}));
    }
}

void witness_wrap(Image& image, Image& inverse, Bits& bits, Bits& next, Draws& draws) {
    static_assert(exponent_bits[1]=='0' && witness_parity==1);
    std::fill(image.begin(),image.end(),0);
    std::fill(bits.begin(),bits.end(),0);
    bits.back() = witness_parity;
    for (int j=0; j<fields; ++j) image[(j+1)*length-1] = witness[j];
    tile(image,inverse);
    square(inverse);
    std::mt19937 random(uint32_t(20261221951ULL));
    for (int draw : {1212,1220}) {
        for (auto& x : draws) x = uint16_t(8*(random()&8191)+4);
        draws.back() = uint16_t(draw);
        std::fill(next.begin(),next.end(),2);
        standalone<1>(inverse,draws,image,bits,next);
        check_sparse(image,next,draw==1212);
        if (draw==1212) {
            // The new draw removes a full radix from the last digit and
            // subtracts one from the first digit across the negated seam.
            draws.back() = 1220;
            parity_restart::check(image,next,draws);
            check_sparse(image,next,0);
        }
    }
    std::cout << "Sparse witness draws 1212 and 1220, restart crossed the wrap" << std::endl;
}

void populate(Image& image, Bits& bits) {
    for (int i=0; i<length; ++i) {
        bits[i] = i>=ref::r;
        for (int j=0; j<fields; ++j) {
            const I x = ref::initial[j][bits[i]];
            image[j*length+i] = U((i+j)%2 ? x-ref::prime[j] : x);
        }
    }
}

template<int Step, bool Inverse>
void verify(const Image& image, const Bits& bits) {
    int ones = 0;
    for (int i=0; i<length; ++i) {
        Wide expected;
        if constexpr (Step==1)
            expected = Inverse ? ref::first_shape(i) : ref::first_digit(i);
        else
            expected = Inverse ? ref::second_coefficient(i) : ref::second_digit(i);
        // The initial amplitude is odd, hence its square preserves this low bit.
        const int bit = Inverse ? ((i&1) ? 0 : bits[i/2]^bits[i/2+length/2]) : bits[i];
        assert(bit==(expected&1));
        ones += bit;
        const U base = Inverse ? Grid::source(i) : U(i);
        for (int j=0; j<fields; ++j) {
            const I q = ref::prime[j];
            const I word = S(image[base+j*(Inverse ? plane : length)]);
            assert(std::abs(word)<q);
            if constexpr (Inverse) assert(std::abs(word)<=ref::limit[j]);
            const I gain = Inverse ? (Step==1 ? ref::initial_square[j] : ref::normalization[j])
                                   : ref::scale[j];
            assert((I(expected%q)*gain-word)%q==0);
        }
    }
    assert(ones==(Step==2 && !Inverse ? 0 : ref::r));
    std::cout << "Step, inverse, matched words and odd entries "
              << Step << " " << Inverse << " " << fields*length << " " << ones << std::endl;
}

void transfer_controls(const Image& inverse, const Bits& bits, const Draws& draws) {
    constexpr auto plan = direct::parameters<1>();
    auto recover = [&](int i) {
        return direct::recover<1>(inverse.data()+Grid::source(i),plane,bits.data(),i);
    };
    auto previous = recover(length-1);
    int misses = 0, faults = 0;
    for (int i=0; i<length; ++i) {
        const auto current = recover(i);
        if (!i) for (S& x : previous.sent) x = -x;
        const auto y = direct::project<1>(current,previous.sent,draws[i]);
        const I top = I(direct::paired<6>(y.terms,plan.hi,y.common));
        const I scaled = (top>>24)*plan.recip;
        const I nearest = -((scaled+(I(1)<<47))>>48);
        misses += nearest!=y.terms[6];
        assert(std::abs(y.terms[6])<=13 && std::abs(y.h)<=10800829);
        if (i==0 || i==32 || i==254 || i==4096 || i==length-1) {
            // Move one transmitted word by exactly q. All its field information
            // survives but the bit deciding the lift is wrong.
            S& w = previous.sent[0];
            const S old = w;
            w += w<0 ? plan.q[5] : -plan.q[5];
            assert((I(w)-old)%plan.q[5]==0 && ((w^old)&1));
            auto wrong = direct::project<1>(current,previous.sent,draws[i]);
            assert(y.terms[7]!=wrong.terms[7]);
            const int prev = (i+length-1)%length;
            const auto prior = recover((prev+length-1)%length);
            const S h = direct::project<1>(previous,prior.sent,draws[prev]).h;
            U words[fields];
            const auto bit = direct::emit<1>(wrong,i ? h : -h,words,1);
            assert(bit!=(ref::first_digit(i)&1));
            int damaged = 0;
            for (int j=0; j<fields; ++j)
                damaged += (ref::first_digit(i)*ref::scale[j]-S(words[j]))%ref::prime[j]!=0;
            assert(damaged>0);
            ++faults;
        }
        previous = current;
    }
    assert(misses>=634195 && faults==5);
    std::cout << "Nearest-only misses and rejected congruent transfers "
              << misses << " " << faults << std::endl;
}
} // namespace

int main() {
    const Banks table = pair_transform::roots();
    for (int j=0; j<fields; ++j) {
        assert(table[j].first[0].value==ref::prime[j]);
        assert(direct::parameters<1>().q[j]==ref::prime[j]);
    }
    Image ordinary(fields*length), reference(fields*length), work(fields*length);
    Bits current(length), next(length,2), comparison(length,2);
    Draws draws(length);
    fill(draws,uint32_t(20261221947ULL));
    populate(ordinary,current);
    tile(ordinary,reference);
    square(reference);
    verify<1,true>(reference,current);
    transfer_controls(reference,current,draws);

    edge_columns<false>(work,ordinary,table);
    middle(work,table);
    standalone<1>(reference,draws,ordinary,current,comparison);
    verify<1,false>(ordinary,comparison);
    boundary<1>(work,reference,ordinary,table,draws,current,next);
    assert(comparison==next);
    current.swap(next);

    tile(ordinary,reference);
    square(reference);
    verify<2,true>(reference,current);
    middle(work,table);
    edge_columns<true>(work,work,table);
    assert(reference==work);
    fill(draws,uint32_t(20261221948ULL));
    std::fill(next.begin(),next.end(),2);
    standalone<3>(work,draws,ordinary,current,next);
    current.swap(next);
    verify<2,false>(ordinary,current);
    fill(draws,uint32_t(20261221949ULL));
    parity_restart::check(ordinary,current,draws);
    verify<2,false>(ordinary,current);
    witness_wrap(ordinary,reference,current,next,draws);
}
