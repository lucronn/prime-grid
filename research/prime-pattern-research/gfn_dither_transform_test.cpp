// Host replay of the CUDA block layouts against the natural-order CPU square.
#include "gfn_dither_transform.cuh"
#include "gfn_dither_ntt.h"
#include <array>
#include <iostream>
#include <random>

namespace {
using namespace dither_transform;
using Lane = std::array<U,16>;

// Each loop over all lanes completes one side of a block barrier.
template<int From, int To, size_t Lanes>
void transpose(std::array<Lane,Lanes>& x) {
    std::array<U,Lanes*16> scratch;
    for (int lane=0; lane<int(Lanes); ++lane)
        for (int i=0; i<16; ++i) scratch[detail::slot<From>(lane,i)] = x[lane][i];
    for (int lane=0; lane<int(Lanes); ++lane)
        for (int i=0; i<16; ++i) x[lane][i] = scratch[detail::slot<To>(lane,i)];
}

template<bool Wide, bool Inverse>
void columns(U* data, const uint2* w) {
    const U q = w[0].x;
    for (int first=0; first<4096; first+=16) {
        std::array<Lane,512> x;
        for (int lane=0; lane<512; ++lane) {
            const int pos = first+lane%16+(lane/16)*4096;
            for (int i=0; i<16; ++i) x[lane][i] = data[pos+i*32*4096];
        }
        if constexpr (!Inverse) {
            for (auto& a : x) detail::run<Wide,false,1,1>(a.data(),q,w,1);
            transpose<512,256>(x);
            for (int lane=0; lane<512; ++lane)
                detail::run<Wide,false,4,2>(x[lane].data(),q,w,2+lane/256);
            transpose<256,16>(x);
            for (int lane=0; lane<512; ++lane)
                detail::run<Wide,false,4,32>(x[lane].data(),q,w,32+lane/16);
        } else {
            for (int lane=0; lane<512; ++lane)
                detail::run<Wide,true,4,32>(x[lane].data(),q,w,32+lane/16);
            transpose<16,256>(x);
            for (int lane=0; lane<512; ++lane)
                detail::run<Wide,true,4,2>(x[lane].data(),q,w,2+lane/256);
            transpose<256,512>(x);
            for (auto& a : x) detail::run<Wide,true,1,1>(a.data(),q,w,1);
        }
        for (int lane=0; lane<512; ++lane) {
            const int pos = first+lane%16+(lane/16)*4096;
            for (int i=0; i<16; ++i) {
                const U a = x[lane][i];
                data[pos+i*32*4096] = Inverse ? detail::reduce(a,q) : a;
            }
        }
    }
}

template<bool Wide>
void replay(U* data, const uint2* w) {
    const U q = w[0].x;
    columns<Wide,false>(data,w);
    for (int block=0; block<512; ++block) {
        const int physical = detail::paired_row(block);
        const int row = detail::row_start(physical);
        U* line = data+4096*physical;
        std::array<Lane,256> x;
        for (int lane=0; lane<256; ++lane) {
            for (int i=0; i<16; ++i) x[lane][i] = line[lane+i*256];
            detail::run<Wide,false,4,512>(x[lane].data(),q,w,row);
        }
        transpose<256,16>(x);
        for (int lane=0; lane<256; ++lane)
            detail::run<Wide,false,4,8192>(x[lane].data(),q,w,row*16+lane/16);
        transpose<16,1>(x);
        for (int lane=0; lane<256; ++lane) {
            const int start = row*256+lane;
            detail::run<Wide,false,3,131072>(x[lane].data(),q,w,start);
            detail::fold<Wide>(x[lane].data(),q,w,start);
            detail::run<Wide,true,3,131072>(x[lane].data(),q,w,start);
        }
        transpose<1,16>(x);
        for (int lane=0; lane<256; ++lane)
            detail::run<Wide,true,4,8192>(x[lane].data(),q,w,row*16+lane/16);
        transpose<16,256>(x);
        for (int lane=0; lane<256; ++lane) {
            detail::run<Wide,true,4,512>(x[lane].data(),q,w,row);
            for (int i=0; i<16; ++i) line[lane+i*256] = x[lane][i];
        }
    }
    columns<Wide,true>(data,w);
}
} // namespace

#ifdef DITHER_COMBINED
void dither_replay_square(uint32_t* data) {
    using namespace dither_transform;
    const auto table = roots();
    for (int j=0; j<fields; ++j) {
        const uint2* w = table.data()+j*length;
        if (j<2) replay<true>(data+j*size,w);
        else replay<false>(data+j*size,w);
    }
}
#else
int main() {
    using namespace dither_transform;
    const auto table = roots();
    std::vector<U> digits(size), work(size);
    std::mt19937 random(20261221);
    for (int field=0; field<fields; ++field) {
        const U q = primes[field];
        const U inv = dither_ntt::detail::power(U((W(1)<<32)%q),q-2,q);
        const W input_scale = W(inv)*inv%q;
        const W output_scale = W(length)*dither_ntt::detail::power(inv,5,q)%q;
        for (int i=0; i<size; ++i) {
            digits[i] = U(random()%q);
            if (i%32 == 0) digits[i] = 0;
            if (i%32 == 31) digits[i] = q-1;
            work[i] = U(input_scale*digits[i]%q);
        }
        const uint2* w = table.data()+field*length;
        if (q != w[0].x) throw std::runtime_error("wrong field order");
        if (field<2) replay<true>(work.data(),w);
        else replay<false>(work.data(),w);
        dither_ntt::square(digits.data(),q,21);
        for (int i=0; i<size; ++i) {
            if (work[i] != output_scale*digits[i]%q) {
                std::cerr << "Mismatch in field " << field << " at position " << i << '\n';
                return 1;
            }
        }
    }
    std::cout << words << " canonical outputs matched across " << fields << " fields\n";
}
#endif
