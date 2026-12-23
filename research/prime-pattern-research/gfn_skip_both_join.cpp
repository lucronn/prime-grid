// Host simulation of the generated grid, with one suspension per collective.
#include <warp.h>
#include <columns.h>
#include <reference.h>
#include "gfn_skip_scale_oracle.h"

namespace pair_transform::detail {
template<bool Inverse, bool Held>
void ring_columns(U* dst, const U* src, const Bank* table, S* scratch) {
    std::array<ColumnWords,ring::threads> send;
    std::array<Lane,ring::threads> lanes;
    for (int i=0; i<ring::threads; ++i) {
        threadIdx.x = i;
        lanes[i] = column_lane_body<Inverse,Held>(dst,src,table,scratch,send.data());
    }
    // Inverse reaches the shared transpose first. Forward exchanges first.
    for (auto lane : lanes) lane.frame.resume();
    for (auto lane : lanes) lane.finish();
}
}

namespace ring {
using Edges = std::array<S,threads>;

template<int A>
void start_block(const U* work, const uint16_t* draws, CarryStorage& storage, int first,
                 const uint8_t* parity, const Bank* roots) {
    std::array<Lane,threads> lanes;
    for (int i=0; i<threads; ++i) {
        threadIdx.x = i;
        lanes[i] = initialize<A>(work,draws,storage,first,parity,roots);
    }
    for (int i=0; i<width; ++i) lanes[i].frame.resume();
    for (auto lane : lanes) lane.finish();
}

template<int A>
void advance_block(U* work, U* current, const uint16_t* draws, CarryStorage& storage,
                   int first, int tile, const uint8_t* parity, uint8_t* next, Edges& edges) {
    for (int warp=0; warp<warps; ++warp) {
        std::array<Lane,width> lanes;
        for (int i=0; i<width; ++i) {
            threadIdx.x = warp*width+i;
            lanes[i] = advance<A>(work,current,draws,storage,first,tile,parity,next,edges[threadIdx.x]);
        }
        for (int i=0; i<width; ++i) {
            threadIdx.x = warp*width+i;
            lanes[i].frame.resume();
        }
        for (auto lane : lanes) lane.finish();
    }
}
}

#include <blocks.h>

namespace {
using namespace ring;
namespace dc = dither_carry;
constexpr int shift = GFN_BASE_SHIFT;
static_assert(blocks==76 && tiles==128 && fields==11 && length==scale_oracle::length);

template<int A>
void check(const Bank* roots) {
    std::vector<U> work(fields*length), expected(fields*length);
    std::vector<uint8_t> parity(length), next(length,255), bits(length,254);
    std::vector<uint16_t> draws(length);
    scale_oracle::prepare(shift,work.data(),parity.data(),draws.data());
    for (int j=0; j<fields; ++j) reference::replay(work.data()+j*length,roots+j);

    {
        auto inverse = work;
        for (int j=0; j<fields; ++j) reference::columns<true>(inverse.data()+j*length,roots+j);
        Residues prior{};
        S last = 0;
        for (int k=-2; k<length; ++k) {
            const int i = (length+k)%length;
            Lift x;
            dc::lift_at<false,A>(inverse.data(),parity.data(),length,i,x,i);
            if (k>=-1) {
                const S h = dc::correction<false,A>(x,prior,i,draws[i]);
                if (k>=0) dc::emit_at<false,A>(x,h,last,expected.data(),bits.data(),length,i,i);
                last = h;
            }
            prior = x.current;
        }
        scale_oracle::verify(shift,A,inverse.data(),expected.data(),bits.data(),draws.data());
    }
    for (int j=0; j<fields; ++j) reference::columns<false>(expected.data()+j*length,roots+j);

    std::vector<U> scratch(scratch_words,0x80000000u);
    std::array<Lane,blocks> grid;
    for (int id=0; id<blocks; ++id)
        grid[id] = pipeline<A>(id,work.data(),scratch.data(),roots,draws.data(),parity.data(),next.data());
    // Initialization runs epoch zero. Alternate block order after each grid barrier.
    for (int epoch=1; epoch<=tiles; ++epoch) {
        for (int k=0; k<blocks; ++k) {
            const auto frame = grid[epoch%2 ? blocks-1-k : k].frame;
            assert(!frame.done());
            frame.resume();
        }
    }
    for (auto block : grid) block.finish();
    assert(next==bits);
    assert(work==expected);
    std::cout << "Joined grid matched " << work.size() << " signed words, "
              << bits.size() << " parities at multiplier " << A << std::endl;
}
}

int main() {
    auto roots = std::make_unique<ring::Bank[]>(ring::fields);
    for (int j=0; j<ring::fields; ++j)
        pair_transform::detail::make_roots(roots.get()+j,pair_transform::primes[j]);
    check<1>(roots.get());
    check<3>(roots.get());
}
