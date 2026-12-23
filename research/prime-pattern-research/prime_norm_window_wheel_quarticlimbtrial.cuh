#pragma once

// One namespace per arithmetic specialization. The asynchronous work stays
// on the default CUDA stream, with a single chain active at a time.
namespace control_gpu { void setup(); void measure(int round); void diagnose_arm(); }
namespace aligned_gpu { void setup(); void measure(int round); void diagnose_arm(); }
namespace limb_gpu { void setup(); void measure(int round); void diagnose_arm(); }

#ifdef QUARTIC_LIMB
#include "prime_norm_window_wheel_quarticdevice.cu"

#ifndef QUARTIC_HOST_TEST
namespace qgpu {
constexpr int arm = QUARTIC_LIMB;
static_assert(period == 16 && arms == 3 && arm >= 0 && arm < arms);

struct Run {
    Trial trial;
    Clocks clocks;
    cudaEvent_t start, stop;
    std::vector<S> reference = std::vector<S>(count);
    std::vector<S> actual = std::vector<S>(count);
    int reference_top = 0;

    Run() {
        check(cudaEventCreate(&start));
        check(cudaEventCreate(&stop));
    }
    ~Run() {
        cudaEventDestroy(start);
        cudaEventDestroy(stop);
    }

    void compare() {
        check(cudaMemcpy(actual.data(),trial.work.input,count*sizeof(S),cudaMemcpyDeviceToHost));
        if (trial.status() != reference_top || actual != reference)
            throw std::runtime_error("limb final state mismatch");
    }
};

Run& state() {
    static Run run;
    return run;
}

void setup() {
    cudaDeviceProp info{};
    check(cudaGetDeviceProperties(&info,0));
    std::printf("DEVICE %s %d %d %d %d\n",info.name,info.major,info.minor,exponent,count);
    resource("outer_forward",outer_kernel<false,modulus2>);
    resource("outer_inverse",outer_kernel<true,modulus2>);
    resource("cubic_project",cubic_project_kernel<modulus2>);
    resource("cubic_interpolate",cubic_interpolate_kernel<modulus2>);
    resource("inner_two",inner_two_kernel<modulus2>);
    resource("lift",carry_detail::lift_kernel);
    using Clock = std::chrono::steady_clock;
    auto start = Clock::now();
    auto& run = state();
    check(cudaDeviceSynchronize());
    std::printf("SETUP %.6f\n",std::chrono::duration<double>(Clock::now()-start).count());
    start = Clock::now();
    auto& trial = run.trial;
    trial.reset();
    for (int i = 0; i < steps; ++i) {
        trial.step(arm,scales[i%period]);
        check(cudaGetLastError());
        if (i < 2 || i+1 == steps) trial.save(arm,i+1);
    }
    run.reference_top = trial.status();
    check(cudaMemcpy(run.reference.data(),trial.work.input,count*sizeof(S),cudaMemcpyDeviceToHost));
    std::printf("CHECKS %.6f\n",std::chrono::duration<double>(Clock::now()-start).count());
}

void measure(int round) {
    auto& run = state();
    run.trial.reset();
    unsigned before = run.clocks.mhz(1);
    check(cudaEventRecord(run.start));
    for (int i = 0; i < steps; ++i) run.trial.step(arm,scales[i%period]);
    check(cudaEventRecord(run.stop));
    check(cudaGetLastError());
    check(cudaEventSynchronize(run.stop));
    float ms = 0;
    check(cudaEventElapsedTime(&ms,run.start,run.stop));
    unsigned after = run.clocks.mhz(1), memory = run.clocks.mhz(2);
    run.compare();
    if (round >= 0)
        std::printf("TIME %d %d %d %.8f %u %u %u\n",round,arm,steps,ms,before,after,memory);
}

void diagnose_arm() {
    auto& run = state();
    diagnose(run.trial,arm);
    run.compare();
}
} // namespace qgpu
#endif
#undef qgpu
#endif
