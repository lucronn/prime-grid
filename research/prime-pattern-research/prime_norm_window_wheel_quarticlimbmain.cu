#include "prime_norm_window_wheel_quarticlimbtrial.cuh"
#include <cstdio>
#include <exception>

int main() {
    try {
        control_gpu::setup();
        aligned_gpu::setup();
        limb_gpu::setup();
        constexpr int orders[][3] = {{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
        void (*visit[])(int) = {control_gpu::measure,aligned_gpu::measure,limb_gpu::measure};
        // Warm all three again after the last file transfer.
        for (int arm : orders[5]) visit[arm](-1);
#ifdef QUARTIC_CHAIN
        constexpr int rounds = 12;
#else
        constexpr int rounds = 18;
#endif
        for (int round = 0; round < rounds; ++round) {
            int row = round/6 == 1 ? 5-round%6 : round%6;
            for (int arm : orders[row]) visit[arm](round);
            std::fflush(stdout);
        }
        control_gpu::diagnose_arm();
        aligned_gpu::diagnose_arm();
        limb_gpu::diagnose_arm();
        std::puts("DONE");
        return 0;
    } catch (const std::exception& error) {
        std::fprintf(stderr,"Quartic limb test failed: %s\n",error.what());
        return 1;
    }
}
