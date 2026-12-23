#pragma once

// One CUDA translation unit per specialization keeps both table sets resident
// and gives each coefficient its own kernels, including the carry kernels.
namespace odd_gpu { void setup(); void visit(int round, int arm); }
namespace even_gpu { void setup(); void visit(int round, int arm); }

#if defined(QUARTIC_ODD) || defined(QUARTIC_EVEN)
#define QUARTIC_PAIRED
#define QUARTIC_PANEL
#define QUARTIC_A 83056058
#define QUARTIC_T 1
#ifdef QUARTIC_ODD
#define QUARTIC_V -235
#define qgpu odd_gpu
#else
#define QUARTIC_V -238
#define qgpu even_gpu
#endif

#include "prime_norm_window_wheel_quarticdevice.cu"

#ifndef QUARTIC_HOST_TEST
namespace qgpu {
static_assert(steps == 8 && arms == 4);
constexpr int parity = QUARTIC_V == -235 ? 0 : 1;
using Clock = std::chrono::steady_clock;

struct Comparison {
    Trial trial;
    Clocks clocks;
    cudaEvent_t start, stop;
    std::vector<S> reference = std::vector<S>(count);
    std::vector<S> actual = std::vector<S>(count);

    Comparison() {
        check(cudaEventCreate(&start));
        check(cudaEventCreate(&stop));
    }
    ~Comparison() {
        cudaEventDestroy(start);
        cudaEventDestroy(stop);
    }
    void compare() {
        check(cudaMemcpy(actual.data(),trial.work.input,count*sizeof(S),cudaMemcpyDeviceToHost));
        if (trial.status() != 0 || actual != reference)
            throw std::runtime_error("paired final state mismatch");
    }
};

Comparison& comparison() {
    static Comparison state;
    return state;
}

void setup() {
    cudaDeviceProp info{};
    check(cudaGetDeviceProperties(&info,0));
    std::printf("DEVICE %s %d %d %d %d %d\n",info.name,info.major,info.minor,
                exponent,count,carry_detail::quartic_v);
    resource("trace_project",trace_project_kernel<modulus2>);
    resource("trace_interpolate",trace_interpolate_kernel<modulus2>);
    resource("full_project",trace_project_kernel<modulus2,true>);
    resource("full_interpolate",trace_interpolate_kernel<modulus2,true>);
    resource("lift",carry_detail::lift_kernel);
    auto start = Clock::now();
    auto& state = comparison();
    check(cudaDeviceSynchronize());
    std::printf("SETUP %.6f\n",std::chrono::duration<double>(Clock::now()-start).count());
    start = Clock::now();
    auto& trial = state.trial;
    for (int arm = parity; arm < arms; arm += 2) {
        trial.reset();
        for (int i = 0; i < steps; ++i) {
            trial.step(arm,scales[i]);
            check(cudaGetLastError());
            if (i < 2 || i+1 == steps) trial.save(arm,i+1);
        }
        if (arm == parity)
            check(cudaMemcpy(state.reference.data(),trial.work.input,count*sizeof(S),cudaMemcpyDeviceToHost));
        state.compare();
    }
    std::printf("CHECKS %.6f\n",std::chrono::duration<double>(Clock::now()-start).count());
}

void visit(int round, int arm) {
    if (arm < 0 || arm >= arms || arm%2 != parity)
        throw std::runtime_error("wrong paired arm");
    auto& state = comparison();
    state.trial.reset();
    unsigned before = state.clocks.mhz(1);
    check(cudaEventRecord(state.start));
    for (int scale : scales) state.trial.step(arm,scale);
    check(cudaEventRecord(state.stop));
    check(cudaGetLastError());
    check(cudaEventSynchronize(state.stop));
    float ms = 0;
    check(cudaEventElapsedTime(&ms,state.start,state.stop));
    unsigned after = state.clocks.mhz(1), memory = state.clocks.mhz(2);
    state.compare();
    if (round >= 0)
        std::printf("TIME %d %d %d %.8f %u %u %u\n",round,arm,steps,ms,before,after,memory);
}
} // namespace qgpu
#endif
#undef qgpu
#endif
