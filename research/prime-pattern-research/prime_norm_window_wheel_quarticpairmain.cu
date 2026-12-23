#include "prime_norm_window_wheel_quarticpair.cuh"
#include <cstdio>
#include <exception>

int main() {
    try {
        odd_gpu::setup();
        even_gpu::setup();
        // Extra warm-up after the last checkpoint file write.
        constexpr int first[] = {0,1,3,2};
        for (int round = -1; round < 32; ++round) {
            for (int position = 0; position < 4; ++position) {
                int k = (round/4)%2 ? 3-position : position;
                int arm = (first[k]+round+4)%4;
                if (arm%2) even_gpu::visit(round,arm);
                else odd_gpu::visit(round,arm);
            }
            std::fflush(stdout);
        }
        std::puts("DONE");
        return 0;
    } catch (const std::exception& error) {
        std::fprintf(stderr,"Paired quartic test failed: %s\n",error.what());
        return 1;
    }
}
