// Serial execution of the generated bootstrap, tile bodies and shuffle sends.
#include <array>
#include <cassert>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <memory>
#include <random>
#include <vector>
#include "gfn_dither_carry.cuh"

namespace fixture {
using namespace dither_carry;
constexpr U scale[] = TAG_SCALES;
constexpr int transfers = 6;
struct State {
    S slope;
    S saved[transfers-1];
};
State lanes[512], retained;
S incoming[transfers];
int turn;
int positions, seams, wrong_wrap, bad_source, stale, poison;
Slope ref_slope;
Quotient ref_z, ref_current;

int tag(U index) {
    const int permuted = int((1054597u*index+5123u)&(size-1))+1;
    return (index&2) ? -permuted : permuted;
}

U input_word(U index, int field) {
    constexpr auto p = parameters<1>();
    const S q = p.q[field];
    const I v = I(tag(index))*scale[field];
    const S canonical = S((v%q+q)%q);
    return U((index ^ field)&1 ? canonical-q : canonical);
}

void verify(int i, Slope prev, const Quotient& previous, const Quotient& current) {
    const S sign = i ? 1 : -1;
    assert(prev.hi == sign*ref_slope.hi);
    for (int j=0; j<fields; ++j) {
        assert(previous.z[j] == sign*ref_z.z[j]);
        assert(current.z[j] == ref_current.z[j]);
    }
    for (int j=0; j<6; ++j) {
        assert(previous.source[j] == sign*ref_z.source[j]);
        assert(current.source[j] == ref_current.source[j]);
    }
    ++positions;
    if (i%32 == 0) ++seams;
}

S shuffle(int col, unsigned mask, S x, int sender) {
    assert(mask == 0xffffffffu && sender == ((col+31)&31) && turn<transfers);
    const int j = turn++;
    const S edge = j ? retained.saved[j-1] : retained.slope;
    const S result = col ? incoming[j] : edge;
    if (col == 31) assert(x == edge);
    incoming[j] = x;
    return result;
}
} // namespace fixture

struct { int x; } threadIdx;
void __syncwarp(unsigned mask) { assert(mask == 0xffffffffu); }
void __syncthreads() {}
int __shfl_sync(unsigned mask, int x, int sender) {
    return fixture::shuffle(threadIdx.x%32,mask,x,sender);
}

#define __device__
#define __forceinline__ inline
#include "host_ring.h"
#undef __device__
#undef __forceinline__

namespace fixture {
struct Block {
    ring::CarryStorage carry;
};

template<int A>
Slope independent(U i, Lift& lift_out) {
    U words[fields];
    for (int j=0; j<fields; ++j) words[j] = input_word(i,j);
    return lift<true,A>(words,nullptr,1,0,lift_out);
}

template<int A>
void seed_reference(int row, const uint16_t* draws) {
    const U final = (U(row*ring::pitch)-1)&(size-1);
    Lift x;
    const Slope prior = independent<A>(final-1,x);
    ref_slope = independent<A>(final,x);
    ref_z = quotient<true,A>(x,prior,final,draws[final]);
}

template<int A>
void one_lane(int i, U* current, int local, const uint16_t* draws, Block& a,
              int first, int tile, U* work) {
    Lift x;
    const auto s = independent<A>(i,x);
    ref_current = quotient<true,A>(x,ref_slope,i,draws[i]);
    U reference[fields];
    emit_at<A>(x,ref_current,ref_z,reference,1,i,0);
    if (i%32 == 0) {
        U damaged[fields];
        auto wrong = ref_z;
        for (S& word : wrong.source) word = 0;
        emit_at<A>(x,ref_current,wrong,damaged,1,i,0);
        bad_source += std::memcmp(damaged,reference,sizeof(reference)) != 0;
        const U earlier = (U(i)-33)&(size-1);
        const auto old_s = independent<A>(earlier-1,x);
        independent<A>(earlier,x);
        const auto old_z = quotient<true,A>(x,old_s,earlier,draws[earlier]);
        independent<A>(i,x);
        emit_at<A>(x,ref_current,old_z,damaged,1,i,0);
        stale += std::memcmp(damaged,reference,sizeof(reference)) != 0;
        wrong = ref_z;
        std::memset(&wrong,0x36,sizeof(wrong));
        emit_at<A>(x,ref_current,wrong,damaged,1,i,0);
        poison += std::memcmp(damaged,reference,sizeof(reference)) != 0;
        if (!i) {
            emit_at<A>(x,ref_current,ref_z,damaged,1,1,0);
            for (int j=0; j<fields; ++j) wrong_wrap += damaged[j] != reference[j];
        }
    }
    turn = 0;
    auto& state = lanes[threadIdx.x];
    ring::advance<A>(work,current,draws,a.carry,first,tile,state.slope,state.saved);
    assert(turn == transfers);
    for (int j=0; j<fields; ++j) assert(current[j*ring::plane+local] == reference[j]);
    ref_slope = s;
    ref_z = ref_current;
}

template<int A>
void run() {
    std::mt19937 rng(2026122197+A);
    std::vector<uint16_t> draws(size);
    for (auto& d : draws) d = uint16_t((rng()&65528)+4);
    std::unique_ptr<U[]> work(new U[fields*size]);
    std::vector<U> scratch(ring::scratch_words,0x5a5a5a5au);
    for (int row=0; row<ring::rows; ++row) {
        for (int j=0; j<fields; ++j) {
            const int start = (row+1)*ring::pitch-32;
            for (int i=start; i<start+32; ++i) work[j*size+i] = input_word(i,j);
        }
    }
    positions = seams = wrong_wrap = bad_source = stale = poison = 0;
    for (int first=0; first<ring::rows; first+=ring::warps) {
        Block a;
        std::memset(&a.carry,0x36,sizeof(a.carry));
        for (int lane=0; lane<32; ++lane) {
            threadIdx.x = lane;
            ring::initialize<A>(work.get(),draws.data(),a.carry,first);
        }
        for (int lane=0; lane<ring::threads; ++lane) {
            threadIdx.x = lane;
            auto& edge_slope = lanes[lane].slope;
            auto& saved = lanes[lane].saved;
            using ring::width;
            LOAD_EDGES
        }
        for (int warp=0; warp<ring::warps; ++warp) {
            const int row = first+warp;
            seed_reference<A>(row,draws.data());
            for (int tile=0; tile<ring::tiles; ++tile) {
                U* current = scratch.data()+(tile%3)*fields*ring::plane;
                retained = lanes[32*warp+31];
                const int base = row*ring::pitch+tile*32;
                for (int j=0; j<fields; ++j) {
                    for (int col=0; col<32; ++col) {
                        const int addr = j*ring::plane+row*32+col;
                        current[addr] = tile == 127 ? 0xffffffffu : input_word(base+col,j);
                    }
                }
                for (int col=0; col<32; ++col) {
                    threadIdx.x = 32*warp+col;
                    one_lane<A>(base+col,current,row*32+col,draws.data(),a,first,tile,work.get());
                }
            }
        }
    }
    assert(positions == int(size) && seams == int(size)/32);
    assert(wrong_wrap == fields && bad_source == seams && stale == seams && poison == seams);
    std::cout << "A, positions, seams, wrap, missing sources, stale, poison "
              << A << " " << positions << " " << seams << " " << wrong_wrap << " "
              << bad_source << " " << stale << " " << poison << std::endl;
}
} // namespace fixture

int main() {
    fixture::run<1>();
    fixture::run<3>();
}
