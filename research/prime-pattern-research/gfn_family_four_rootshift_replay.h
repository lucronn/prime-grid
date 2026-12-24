// Host replay of the internal carry and both column phases, including
// the real bank tag and pitched address from each schedule entry.
#pragma once
#include "cooperative_host.hpp"
namespace ring {
using pair_transform::Bank;
}
#include <gfn_aligned_octet_dispatch.cuh>
#include "rootshift_constants.hpp"

namespace {
namespace tr = pair_transform::detail;

void pitched_forward(U* address, const pair_transform::Compact& table) {
    const int q = table.first[0].value;
    int scratch[8192];
    tr::ColumnWords sent[512];
    for (int lane=0; lane<512; ++lane)
        tr::column_phase<true,false,false>(address,address,&table,q,scratch,lane,sent,true);
    for (int lane=511; lane>=0; --lane)
        tr::column_phase<true,false,false>(address,address,&table,q,scratch,lane,sent,false);
    for (int lane=511; lane>=0; --lane)
        tr::column_phase<false,false,false>(address,address,&table,q,scratch,lane,sent,false);
}

template<int A>
void interface_check(const State& live, Image& work, const Draws& draws,
                     const Bits& old, pair_transform::Bank* bank) {
    using Map = rotated_square::Map;
    using host_carry::groups;
    static_assert(groups==32 && n==ring::length);
    Bits next(n,255);
    auto workers = std::make_unique<host_carry::CarryGroup[]>(groups);
    int progress[groups]{};
    int started = 0;
    for (unsigned long long epoch=0; epoch<ring::epochs; ++epoch) {
        for (int id=0; id<ring::blocks; ++id) {
            const U word = ring::dispatch_words[id][epoch];
            const int t = int(word)>>24;
            if (t<0) {
                assert(t==-1);
                continue;
            }
            const int g = id-8;
            assert(g>=0 && g<groups && t==progress[g]);
            ++progress[g];
            if (!t) {
                workers[g].seed_group<A>(work,draws,g,0,old);
                ++started;
            }
            if (t==127) assert(started==groups);
            workers[g].step<A>(work,draws,g,t,old,next);
        }
    }
    assert(next==live.bits);
    for (int count : progress) assert(count==128);

    Image pitched(n);
    int wrong_half = 0, wrong_root = 0, changed = 0, different_inverse = 0;
    for (int f=0; f<11; ++f) {
        const int q = ref::fields[f];
        const int beta = fourth_root[f];
        const U* digits = live.digits.data()+f*n;
        const auto offset = [=](int i) { return Map::source(i)+f*Map::plane; };
        for (int i=0; i<n; ++i) {
            const int64_t x = int(digits[i]);
            const int64_t y = int(work[offset(i)]);
            const bool upper = weighted_carry && i>=n/2;
            assert(std::abs(y)<q && (y-x*(upper ? beta : 1))%q==0);
            wrong_half += (y-x*(upper ? 1 : beta))%q!=0;
            if (i>=n/2) wrong_root += (y+x*beta)%q!=0;
        }

        tr::make_roots(bank,q);
        pair_transform::Compact table{};
        for (int lane=0; lane<320; ++lane) pair_transform::copy_vector(table,*bank,lane);
        Image ordinary_plane(digits,digits+n);
        columns<false>(ordinary_plane.data(),&table);
        bool seen[256]{};
        for (const auto& row : ring::dispatch_words) {
            for (int epoch=0; epoch<ring::epochs; ++epoch) {
                const U word = row[epoch];
                if ((word&3)!=1) continue;
                const int slot = (word>>2)&1;
                if (int((row[ring::epochs]>>(4*slot))&15)!=f) continue;
                const int half = (word>>3)&1;
                const int plane = (word>>13)&2047;
                const int block = 2*(plane/11)+half;
                assert(plane%11==f && block<256 && !seen[block]);
                seen[block] = true;
                const U base = (word&0xffe008u)*2;
                assert(base==offset(block*16));
                pitched_forward(work.data()+base,table);
            }
        }
        for (bool complete : seen) assert(complete);
        for (int i=0; i<n; ++i) {
            pitched[i] = work[offset(i)];
            changed += pitched[i]!=ordinary_plane[i];
            assert((int64_t(int(pitched[i]))-int(ordinary_plane[i]))%q==0);
        }
        // Feed both outputs directly through the remaining layers.
        replay(pitched.data(),bank,true);
        replay(ordinary_plane.data(),bank,true);
        for (int i=0; i<n; ++i) {
            different_inverse += pitched[i]!=ordinary_plane[i];
            assert((int64_t(int(pitched[i]))-int(ordinary_plane[i]))%q==0);
        }
    }
    assert(wrong_half && wrong_root);
    std::cout << "Internal A, words per comparison, different forward/inverse, wrong half/root "
              << A << ' ' << 11*n << ' ' << changed << ' ' << different_inverse << ' '
              << wrong_half << ' '
              << wrong_root << std::endl;
}
} // namespace
