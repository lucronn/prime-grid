// In-process emulation of the upper 512 lanes and their warp shuffles.
#include <gfn_dither_carry.cuh>
#include <cstring>

struct { int x; } threadIdx;
namespace warp_host {
struct State {
    int slope;
    int saved[5];
};
State edge;
int incoming[6], transfer, bootstrap_arrivals;
}

void __syncwarp(unsigned mask) { assert(mask == 0xffffffffu); }
void __syncthreads() {
    assert(threadIdx.x >= 512 && threadIdx.x < 1024);
    ++warp_host::bootstrap_arrivals;
}

int __shfl_sync(unsigned mask, int value, int sender) {
    using namespace warp_host;
    const int col = threadIdx.x%32;
    assert(sender == (col+31)%32 && mask == 0xffffffffu && transfer < 6);
    const int j = transfer++;
    const int seam = j ? edge.saved[j-1] : edge.slope;
    const int result = col ? incoming[j] : seam;
    if (col == 31) assert(value == seam);
    incoming[j] = value;
    return result;
}

#include "wide_carry.h"
namespace ring {
struct Ports {
    U* dst;
    const U* src;
    bool inverse, held;
};
}
COLUMN_REPLAY

void physical_image(const Image& logical, Image& physical, bool check) {
    for (int j=0; j<fields*length; j+=width) {
        const int tile = j%pitch/width;
        const int key = (tile*fields+j/length)*rows+j%length/pitch;
        const int offset = tiled ? key*width : j;
        if (check) {
            assert(std::equal(logical.data()+j,logical.data()+j+width,physical.data()+offset));
        } else {
            std::copy_n(logical.data()+j,width,physical.data()+offset);
        }
    }
}

struct Epoch {
    std::vector<int> inverse, forward;
    int tile = -1;
};

using Plan = std::array<Epoch,146>;

Plan schedule() {
    Plan plan{};
    int i = 0, f = 0, t = 0, e = 0;
    constexpr int last = (tiles-1)*column_blocks;
    for (int j=last; j<tiles*column_blocks; ++j) plan[0].inverse.push_back(j);
    auto add = [&](int ni, int nf, bool carry) {
        auto& wave = plan.at(e++);
        while (ni-- && i<last) wave.inverse.push_back(i++);
        while (nf-- && f<column_blocks*t) wave.forward.push_back(f++);
        if (carry) wave.tile = t++;
    };
    add(2,0,false);
    for (int k=0; k<16; ++k) {
        add(20,20,false);
        add(34,2,true);
        for (int r=0; r<3; ++r) add(18,22,true);
        for (int r=0; r<3; ++r) add(22,18,true);
        add(2,34,true);
    }
    add(0,22,false);
    assert(e == int(plan.size()) && i == last && f == tiles*column_blocks && t == tiles);
    return plan;
}

// No other half may read a task written in this epoch. Each carry owns
// one 16-row group in each task and the columns have disjoint addresses.
bool valid(const Plan& plan) {
    std::array<int,tiles*column_blocks> stage{};
    int next = 0;
    for (const auto& e : plan) {
        if (e.inverse.size()+e.forward.size()>blocks) return false;
        auto result = stage;
        if (e.tile>=0) {
            if (e.tile!=next++) return false;
            for (int j=0; j<column_blocks; ++j) {
                if (!e.tile && stage[(tiles-1)*column_blocks+j]!=1) return false;
                const int index = e.tile*column_blocks+j;
                if (stage[index]!=1) return false;
                result[index] = 2;
            }
        }
        for (int i : e.inverse) {
            if (stage.at(i)!=0 || result[i]!=0) return false;
            result[i] = 1;
        }
        for (int i : e.forward) {
            if (stage.at(i)!=2 || result[i]!=2) return false;
            result[i] = 3;
        }
        stage = result;
    }
    return next==tiles && std::all_of(stage.begin(),stage.end(),[](int s){return s==3;});
}

struct Upper {
    CarryStorage carry;
    warp_host::State lanes[threads];
};

template<int A>
void carry_group(U* work, const uint16_t* draws, Upper& a, int group, int t) {
    const int first = group*warps;
    if (!t) {
        warp_host::bootstrap_arrivals = 0;
        for (int lane=0; lane<threads; ++lane) {
            threadIdx.x = threads+lane;
            initialize<A>(work,draws,a.carry,first);
        }
        assert(warp_host::bootstrap_arrivals == threads);
        for (int lane=0; lane<threads; ++lane) {
            threadIdx.x = threads+lane;
            auto& edge_slope = a.lanes[lane].slope;
            auto& saved = a.lanes[lane].saved;
            SEED_REGISTERS
        }
    }
    for (int lane=0; lane<threads; ++lane) {
        threadIdx.x = threads+lane;
        if (!(lane%32)) warp_host::edge = a.lanes[lane+31];
        warp_host::transfer = 0;
        auto& state = a.lanes[lane];
        advance<A>(work,draws,a.carry,first,t,state.slope,state.saved);
        assert(warp_host::transfer == 6);
    }
}

template<int A>
void wide(Image& work, const Draws& draws, const std::vector<Bank>& table) {
    const Plan plan = schedule();
    assert(valid(plan));
    Plan damaged = plan;
    damaged[1].tile = 0;
    assert(!valid(damaged));
    damaged = plan;
    damaged[2].forward.push_back(0);
    assert(!valid(damaged));
    std::mt19937 random(2026122157+A);
    std::array<int,2*blocks> order;
    std::iota(order.begin(),order.end(),0);
    std::vector<Upper> upper(rows/warps);
    for (auto& a : upper) std::memset(&a,0x36,sizeof(a));
    int wrong_bank = 0, columns = 0, groups = 0;
    for (int e=0; e<int(plan.size()); ++e) {
        const auto& wave = plan[e];
        if (wave.tile>=0) wrong_bank += (wave.tile^e)&1;
        std::shuffle(order.begin(),order.end(),random);
        for (int role : order) {
            if (role>=blocks) {
                const int group = role-blocks-8;
                if (group>=0 && wave.tile>=0) {
                    carry_group<A>(work.data(),draws.data(),upper[group],group,wave.tile);
                    ++groups;
                }
                continue;
            }
            const int f = int(wave.forward.size());
            if (role>=f+int(wave.inverse.size())) continue;
            const bool inverse = role>=f;
            const int j = inverse ? wave.inverse[role-f] : wave.forward[role];
            const int field = j%column_blocks/2;
            const int t = j/column_blocks;
            const int base = tiled ? (t*fields+field)*plane : field*length+t*width;
            U* addr = work.data()+base+16*(j%2);
            const Ports task{addr,addr,inverse,false};
            S shared[8192];
            dispatch<true>(task,table.data()+field,shared);
            // All 512 lower lanes have written their shared transpose.
            dispatch<false>(task,table.data()+field,shared);
            ++columns;
        }
    }
    assert(columns==5632 && groups==4096 && wrong_bank==64);
    std::cout << "Column tasks, carry groups, wrong-parity epochs "
              << columns << " " << groups << " " << wrong_bank << std::endl;
}
