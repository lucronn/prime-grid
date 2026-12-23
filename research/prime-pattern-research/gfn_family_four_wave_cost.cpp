// Compare only the two Euler branches with a common, single-threaded join.
#define FOUR_WAVE_SERIAL
#include "gfn_family_four_wave.cuh"
#include "fast_gate.cuh"
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <ctime>

namespace {
using namespace four_wave;
using Clock = std::chrono::steady_clock;
constexpr U width = four_gate::width;
constexpr U capacity = 1u<<19;
static Hit records[capacity];
static Plan plan;
static W positions[width];

void require(bool ok) {
    if (!ok) throw std::runtime_error("invalid paired timing");
}

struct Time {
    std::clock_t cpu = std::clock();
    Clock::time_point wall = Clock::now();

    void print(Time start) const {
        std::printf(" %.9f %.9f",double(cpu-start.cpu)/CLOCKS_PER_SEC,
                    std::chrono::duration<double>(wall-start.wall).count());
    }
};

void measure(const std::vector<uint4>& rows, W start, U fast) {
    four_gate::require_range(start,1);
    require(start >= (W(1)<<60) && fast<=1);
    U masked = 0, used = 0;
    blockIdx.x = 0;
    const Time begin;
    if (fast) fast_gate::gate(rows.data(),U(rows.size()),start,&masked,&used,positions,width);
    else four_gate::gate(rows.data(),U(rows.size()),start,&masked,&used,positions,width);
    const Time middle;
    require(used && used<=masked && masked<=width);
    Output out{};
    for (blockIdx.x=0; blockIdx.x<used; ++blockIdx.x)
        screen<320>(positions,&plan,20,&out,records,capacity,0,nullptr);
    require(!out.errors && !out.hits && out.checks<=W(used)*side*side);
    const Time finish;
    std::printf("%llu %u %u %u %llu %llu",static_cast<unsigned long long>(start),
                fast,masked,used,out.checks,out.hits);
    middle.print(begin);
    finish.print(begin);
    for (U i=0; i<used; ++i) std::printf(" %llu",static_cast<unsigned long long>(positions[i]));
    std::putchar('\n');
}
} // namespace

int main() {
    const Time start;
    require(std::fread(&plan,sizeof(plan),1,stdin)==1);
    const auto rows = four_gate::mask_rows();
    const Time prepared;
    std::printf("Setup");
    prepared.print(start);
    std::putchar('\n');
    W t;
    U fast;
    while (std::fread(&t,sizeof(t),1,stdin)==1) {
        require(std::fread(&fast,sizeof(fast),1,stdin)==1);
        measure(rows,t,fast);
    }
    return std::feof(stdin) && std::fflush(stdout)==0 ? 0 : 1;
}
