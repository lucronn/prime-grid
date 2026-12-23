// Run both screens in the same host binary with the same mask and gate.
#define FOUR_WAVE_SERIAL
#include "gfn_family_four_wave.cuh"
#include "baseline.cuh"
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <ctime>

namespace {
using progression::U;
using progression::W;
using Clock = std::chrono::steady_clock;
constexpr U width = four_gate::width;
constexpr U capacity = 4096;
static W positions[width];
static baseline::Plan original;
static four_wave::Plan grouped;

void require(bool ok) {
    if (!ok) throw std::runtime_error("inconsistent screen comparison");
}

struct Start {
    std::clock_t cpu = std::clock();
    Clock::time_point wall = Clock::now();

    void report() const {
        const auto seconds = std::chrono::duration<double>(Clock::now()-wall).count();
        const auto work = double(std::clock()-cpu)/CLOCKS_PER_SEC;
        std::printf(" %.9f %.9f",work,seconds);
    }
};

void measure(const std::vector<uint4>& rows, W start, U arm) {
    four_gate::require_range(start,1);
    require(start >= (W(1)<<48) && arm<=1);
    U masked = 0, used = 0;
    blockIdx.x = 0;
    const Start begin;
    four_gate::gate(rows.data(),U(rows.size()),start,&masked,&used,positions,width);
    require(used && used<=masked && masked<=width);
    W probes;
    if (arm) {
        static four_wave::Hit hits[capacity];
        four_wave::Output out{};
        for (blockIdx.x=0; blockIdx.x<used; ++blockIdx.x)
            four_wave::screen<320>(positions,&grouped,20,&out,hits,capacity,0,nullptr);
        require(!out.errors && !out.hits);
        probes = out.checks;
    } else {
        static baseline::Hit hits[capacity];
        baseline::Output out{};
        for (blockIdx.x=0; blockIdx.x<used; ++blockIdx.x)
            baseline::screen<320>(positions,&original,20,&out,hits,capacity,0,nullptr);
        require(!out.errors && !out.hits);
        probes = out.checks;
    }
    begin.report();
    std::printf(" %u %u %llu",masked,used,static_cast<unsigned long long>(probes));
    for (U i=0; i<used; ++i) std::printf(" %llu",static_cast<unsigned long long>(positions[i]));
    std::putchar('\n');
}
} // namespace

int main() {
    const Start setup;
    require(std::fread(&original,sizeof(original),1,stdin)==1);
    require(std::fread(&grouped,sizeof(grouped),1,stdin)==1);
    const auto rows = four_gate::mask_rows();
    setup.report();
    std::putchar('\n');
    W start;
    U arm;
    while (std::fread(&start,sizeof(start),1,stdin)==1) {
        require(std::fread(&arm,sizeof(arm),1,stdin)==1);
        measure(rows,start,arm);
    }
    return std::feof(stdin) && std::fflush(stdout)==0 ? 0 : 1;
}
