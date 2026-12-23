// Compare the fused carry or its two rotation tables on one residue pair.
#define QUARTIC_LIMB 2
#define QUARTIC_EMIT 1
#include "prime_norm_window_wheel_quarticdevice.cu"

#ifndef QUARTIC_HOST_TEST
namespace qgpu {
static_assert(arms == 2 && (steps == 96 || steps == 16));

struct Snapshot {
    std::vector<S> digits = std::vector<S>(count);
    int top = 0;

    void read(const Trial& trial) {
        top = trial.status();
        check(cudaMemcpy(digits.data(),trial.work.input,count*sizeof(S),cudaMemcpyDeviceToHost));
    }
    void compare(const Snapshot& other) const {
        if (digits != other.digits || top != other.top)
            throw std::runtime_error("carry checkpoint mismatch");
    }
};

int recoveries(const Trial& trial, int arm) {
    int retries;
    check(cudaMemcpy(&retries,trial.work.state+4,sizeof(int),cudaMemcpyDeviceToHost));
    if (retries < 0 || retries >= trial.limit)
        throw std::runtime_error("invalid recovery count");
#ifndef QUARTIC_TURN
    if (!arm && retries) throw std::runtime_error("unexpected ordinary carry recovery");
#else
    (void)arm;
#endif
    return retries;
}

void execute(Trial& trial, int arm) {
    for (int i = 0; i < trial.limit; ++i) trial.step(arm,scales[i%period]);
    check(cudaGetLastError());
}

#ifdef QUARTIC_TURN
void time_recovery(Trial& trial, cudaEvent_t first, cudaEvent_t last,
                   const Snapshot& expected, Snapshot& actual) {
    // The initial flag write, reset and full verification are outside the timer.
    for (int i = 0; i < 8; ++i) {
        int forced = i%4 == 1 || i%4 == 2;
        trial.reset();
        trial.limit = 2;
        check(cudaMemset(trial.work.state+3,forced,sizeof(int)));
        check(cudaEventRecord(first));
        execute(trial,0);
        check(cudaEventRecord(last));
        check(cudaEventSynchronize(last));
        float ms;
        check(cudaEventElapsedTime(&ms,first,last));
        actual.read(trial);
        actual.compare(expected);
        if (recoveries(trial,0) != forced) throw std::runtime_error("replay timing count");
        std::printf("REPLAY %d %d %.8f\n",i,forced,ms);
    }
}
#endif

void benchmark() {
    cudaDeviceProp info{};
    check(cudaGetDeviceProperties(&info,0));
    std::printf("DEVICE %s %d %d %d %d\n",info.name,info.major,info.minor,exponent,count);
    resource("outer_forward",outer_kernel<false,modulus2>);
    resource("outer_inverse",outer_kernel<true,modulus2>);
    resource("cubic_project",cubic_project_kernel<modulus2>);
    resource("cubic_interpolate",cubic_interpolate_kernel<modulus2>);
    resource("inner_two",inner_two_kernel<modulus2>);
    resource("lift",carry_detail::lift_kernel);
    resource("emit",carry_detail::emit_kernel);
    resource("head",carry_detail::head_kernel);
    resource("finish",carry_detail::finish_emit);
#ifdef QUARTIC_TURN
    resource("turn_forward",outer_kernel<false,modulus2,Turn>);
    resource("turn_inverse",outer_kernel<true,modulus2,Turn>);
    resource("turn_two",inner_two_kernel<modulus2,Turn>);
#ifdef QUARTIC_TRIPLE
    resource("triple_forward",outer_kernel<false,modulus2,Turn,TripleBridge>);
    resource("triple_inverse",outer_kernel<true,modulus2,Turn,TripleBridge>);
    resource("triple_two",inner_two_kernel<modulus2,Turn,PhaseGroup>);
#elif defined(QUARTIC_BRIDGE) || defined(QUARTIC_SINGLE)
    resource("bridge_forward",outer_kernel<false,modulus2,Turn,TripleBridge>);
    resource("bridge_inverse",outer_kernel<true,modulus2,Turn,TripleBridge>);
#ifdef QUARTIC_SINGLE
    resource("single_forward",outer_kernel<false,modulus2,Turn,TripleBridge,true>);
    resource("single_inverse",outer_kernel<true,modulus2,Turn,TripleBridge,true>);
    resource("single_two",inner_two_kernel<modulus2,Turn,Pair,true>);
    resource("single_project",cubic_project_kernel<modulus2,true>);
    resource("single_interpolate",cubic_interpolate_kernel<modulus2,true>);
#ifdef QUARTIC_FOLD
    resource("fold_forward",outer_kernel<false,modulus2,Turn,TripleBridge,true,true>);
    resource("fold_inverse",outer_kernel<true,modulus2,Turn,TripleBridge,true,true>);
    resource("fold_two",inner_two_kernel<modulus2,Turn,Pair,true,true>);
#endif
#endif
#endif
#ifdef QUARTIC_SIXTEEN
    resource("sixteen_two",sixteen_two_kernel<modulus2>);
#endif
#ifdef QUARTIC_SHUFFLE
    resource("shuffle_two",shuffle_two_kernel<modulus2>);
#endif
    Snapshot two_step;
#endif
    using Clock = std::chrono::steady_clock;
    auto start = Clock::now();
    Trial trial;
    Clocks clocks;
    cudaEvent_t first, last;
    check(cudaEventCreate(&first));
    check(cudaEventCreate(&last));
    Snapshot reference, actual;
    check(cudaDeviceSynchronize());
    std::printf("SETUP %.6f\n",std::chrono::duration<double>(Clock::now()-start).count());

    start = Clock::now();
    for (int stop : {1,2,steps}) {
        for (int arm : {0,1}) {
            trial.reset();
            trial.limit = stop;
            execute(trial,arm);
            trial.save(arm,stop);
            if (arm == 0) reference.read(trial);
            else {
                actual.read(trial);
                actual.compare(reference);
            }
        }
        if (stop == 2) {
#ifdef QUARTIC_TURN
            two_step = reference;
#endif
            trial.reset();
            trial.limit = stop;
            // Poison just the sticky retry word. The replay must consume it
            // and clear it before step two reads the new recoded input.
            check(cudaMemset(trial.work.state+3,1,sizeof(int)));
            execute(trial,1);
            actual.read(trial);
            actual.compare(reference);
            if (recoveries(trial,1) != 1) throw std::runtime_error("missing forced recovery");
        }
    }
    std::printf("CHECKS %.6f\n",std::chrono::duration<double>(Clock::now()-start).count());

    for (int arm : {1,0}) {
        trial.reset();
        execute(trial,arm);
        actual.read(trial);
        actual.compare(reference);
    }
    int total_retries = 0, minimum = steps, maximum = 0;
#ifdef QUARTIC_TURN
    int control_retries = -1;
#endif
    for (int round = 0; round < 16; ++round) {
        for (int position : {0,1}) {
            int lead = round%4 == 1 || round%4 == 2;
            int arm = position^lead;
            trial.reset();
            unsigned before = clocks.mhz(1);
            check(cudaEventRecord(first));
            execute(trial,arm);
            check(cudaEventRecord(last));
            check(cudaEventSynchronize(last));
            float ms;
            check(cudaEventElapsedTime(&ms,first,last));
            unsigned after = clocks.mhz(1), memory = clocks.mhz(2);
            actual.read(trial);
            actual.compare(reference);
            int retries = recoveries(trial,arm);
            if (arm) {
                total_retries += retries;
                minimum = std::min(minimum,retries);
                maximum = std::max(maximum,retries);
            }
#ifdef QUARTIC_TURN
            else {
                if (control_retries >= 0 && control_retries != retries)
                    throw std::runtime_error("inconsistent control recovery count");
                control_retries = retries;
            }
#endif
            std::printf("TIME %d %d %d %.8f %u %u %u\n",round,arm,steps,ms,before,after,memory);
        }
        std::fflush(stdout);
    }
    for (int arm : {0,1}) {
        diagnose(trial,arm);
        actual.read(trial);
        actual.compare(reference);
        int expected = arm ? minimum : 0;
#ifdef QUARTIC_TURN
        if (control_retries != minimum) throw std::runtime_error("different carry recovery counts");
        expected = minimum;
#endif
        if (recoveries(trial,arm) != expected || maximum != minimum)
            throw std::runtime_error("inconsistent recovery counts");
    }
#ifdef QUARTIC_TURN
    time_recovery(trial,first,last,two_step,actual);
#endif
    std::printf("RECOVERY 1 %d %d %d\n",total_retries,minimum,maximum);
    check(cudaEventDestroy(first));
    check(cudaEventDestroy(last));
    std::puts("DONE");
}
} // namespace qgpu

int main() {
    try {
        qgpu::benchmark();
        return 0;
    } catch (const std::exception& error) {
        std::fprintf(stderr,"Combined carry trial failed: %s\n",error.what());
        return 1;
    }
}
#endif
