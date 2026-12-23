#pragma once
#include <array>
#include <cassert>
#include <cstdint>
#include <vector>

// Serial warp replay. Even lanes publish before their odd partners at
// bootstrap. For each tile the lane-31 input is the preceding tile's slope.
static struct { unsigned x; } threadIdx;
static int sent[32][6], component, arrivals;
static bool bootstrap, publishing;

static int __shfl_sync(unsigned mask, int word, int source) {
    const int lane = threadIdx.x%32;
    assert(source==(bootstrap ? lane^1 : (lane+31)%32));
    assert(mask==0xffffffffu);
    assert(component<(bootstrap ? 6 : 1));
    if (!bootstrap) {
        assert(!publishing);
        if (lane==31) assert(word==sent[31][0]);
    }
    sent[lane][component] = word;
    return sent[source][component++];
}

#include <gfn_discovery_direct_ring.cuh>
namespace ring {
using pair_transform::Bank;
}
#include <gfn_aligned_octet_dispatch.cuh>

namespace {
using namespace ring;
using Image = std::vector<U>;
using Bits = std::vector<uint8_t>;
using Draws = std::vector<uint16_t>;
static_assert(epochs==143 && blocks==40 && threads==512 && block_threads==896 && tiles==128);

struct CarryGroup {
    CarryStorage state{};
    int progress[13]{}, owner[13]{}, migrations = 0;

    template<int A>
    int step(Image& data, const Draws& draws, const Bits& bits, Bits& next,
             int block, int epoch, U word) {
        const int first = first_row(block), count = row_count(block);
        assert(first==12*block+std::min(block,32) && count==12+(block<32));
        if (epoch==1) {
            bootstrap = true;
            arrivals = 0;
            for (int lane=0; lane<384; ++lane) {
                threadIdx.x = threads+lane;
                component = 0;
                initialize<A>(data.data(),draws.data(),state,first,count,bits.data());
                assert(component==(lane<32 ? 6 : 0));
                assert(arrivals==lane+1);
            }
            bootstrap = false;
        }
        int issued = 0;
        bool touched[13]{};
        for (int warp=0; warp<12; ++warp) {
            const auto job = carry_job(word,block,warp);
            if (!job.active) continue;
            const int r = job.r, t = job.t;
            assert(epoch>0 && epoch<epochs-1 && 0<=r && r<count && !touched[r]);
            assert(t==progress[r] && t<tiles);
            assert(epoch==1+t+t/10+(r>=12-t%10));
            touched[r] = true;
            migrations += t && owner[r]!=warp;
            owner[r] = warp;
            ++progress[r];
            ++issued;

            // Run the actual stores for all lanes up to __syncwarp, then
            // repeat each identical store and consume the published words.
            sent[31][0] = state.seed[r];
            for (bool first_pass : {true,false}) {
                publishing = first_pass;
                for (int col=0; col<width; ++col) {
                    const int index = (first+r)*pitch+t*width+col;
                    assert(next[index]==2);
                    component = 0;
                    threadIdx.x = threads+warp*width+col;
                    advance<A>(data.data(),draws.data(),state,first,r,t,bits.data(),next.data());
                    assert(component==int(!publishing));
                    assert(publishing ? next[index]==2 : next[index]<=1);
                }
            }
        }
        return issued;
    }
};
} // namespace
