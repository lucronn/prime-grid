#pragma once

#include "gfn_dither_columns.cuh"
#include "gfn_dither_shuffle.cuh"
#include <algorithm>
#include <array>
#include <cassert>
#include <vector>

namespace column_test {
using namespace dither_transform;

// A complete tile must be a permutation, and every single-word
// warp instruction must access all 32 shared banks exactly once.
template<int Count, class Slot>
void banks(Slot slot) {
    std::array<bool,256*Count> seen{};
    for (int i=0; i<Count; ++i) {
        for (int first=0; first<256; first+=32) {
            U mask = 0;
            for (int t=first; t<first+32; ++t) {
                const int address = slot(t,i);
                assert(address>=0 && address<int(seen.size()) && !seen[address]);
                seen[address] = true;
                mask |= U(1)<<(address%32);
            }
            assert(mask==~U(0));
        }
    }
}

template<bool Swapped>
void geometry() {
    banks<32>([](int lane, int i) {
        return dither_columns::slot<Swapped>(lane,i/16,i%16);
    });
    banks<16>(dither_shuffle::slot<Swapped>);
    for (int lane=0; lane<256; ++lane) {
        for (int i=0; i<16; ++i) {
            const int h = lane/16;
            for (int s=0; s<2; ++s) {
                const int addr = dither_columns::offset<Swapped>(lane,s,i);
                assert(addr%4096==lane%16);
                const int row = addr/4096;
                if (Swapped) assert(detail::row_start(row)-512==32*h+16*s+i);
                else assert(row==32*i+16*s+h);
            }
            const int addr = dither_shuffle::offset(lane,i);
            assert(addr%4096==lane%8 && addr/4096==32*i+lane/8);
        }
    }
}

template<bool Wide, bool Inverse>
void compare(U* data, const uint2* w, void reference(U*,const uint2*)) {
    geometry<Inverse>();
    const U q = w[0].x;
    std::vector<U> expected(data,data+size), trial(size);
    reference(expected.data(),w);
    for (bool shuffle : {false,true}) {
        std::copy_n(data,size,trial.data());
        if (shuffle) dither_shuffle::replay<Wide,Inverse>(trial.data(),w);
        else dither_columns::replay<Wide,Inverse>(trial.data(),w);
        assert(trial==expected);
        if constexpr (Inverse && !Wide) {
            std::copy_n(data,size,trial.data());
            if (shuffle) dither_shuffle::replay<Wide,true,true>(trial.data(),w);
            else dither_columns::replay<Wide,true,true>(trial.data(),w);
            int high = 0;
            for (int i=0; i<size; ++i) {
                assert(trial[i]<2*q && trial[i]%q==expected[i]);
                high += trial[i]>=q;
            }
            assert(high>0 && high<size);
        }
    }
    // Continue the independent square with the new layout's output.
    for (int i=0; i<size; ++i)
        data[i] = Inverse ? trial[i]%q : trial[i];
}
} // namespace column_test
