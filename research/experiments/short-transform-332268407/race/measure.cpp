#include "inputs.h"
#include <array>
#include <algorithm>

// Use identical full-sized inputs and rotate path order between samples.
int main(int argc, char **argv) {
    std::setvbuf(stdout, nullptr, _IONBF, 0);
    try {
        if (argc < 2 || argc > 4) throw std::invalid_argument("expected one to three path indices");
        const fs::path work = fs::path("..");
        const Big x = read_value(work / "idle-stream/gmp-15543.bin");
        const Big d = read_value(work / "idle-stream/gmp-product-15543.bin");
        const Big expected = read_value(work / "cpu-dwt/checked-15607/end-x.bin");
        const Big product = read_value(work / "cpu-dwt/checked-15607/end-d.bin");
        engine_gpu_flat gpu(exponent, 4, 0, false);
        const unsigned paths = argc - 1;
        std::array<unsigned, 3> mode{};
        auto select_path = [&](unsigned r) {
#ifdef MARIN_FIELD_TRIAL
            gpu.field_mode(mode[r]);
            return 1u;
#else
            return mode[r];
#endif
        };
        for (unsigned r = 0; r < paths; ++r) {
            std::string arg(argv[r + 1]);
            if (arg.size() != 1 || arg[0] < '0' || arg[0] > '5') throw std::invalid_argument("mode");
            mode[r] = arg[0] - '0';
            upload(gpu, r, x);
            gpu.series(r, 3, 1, select_path(r));
            gpu.sync();
        }
        // 1 + 7 x 9 = one complete 64-step Gerbicz-Li block.
        for (unsigned round = 0; round < 7; ++round) {
            for (unsigned k = 0; k < paths; ++k) {
                const unsigned r = (k + round) % paths;
                std::this_thread::sleep_for(std::chrono::milliseconds(850));
                const unsigned path = select_path(r);
                const auto start = Clock::now();
                gpu.series(r, 3, 9, path);
                gpu.sync();
                const double ms = std::chrono::duration<double,std::milli>(Clock::now() - start).count();
                std::printf("SAMPLE %u %u %.5f\n", mode[r], round, ms / 9);
            }
        }
        bool ok = true;
        for (unsigned r = 0; r < paths; ++r) {
            bool matched = read_reg(gpu, r) == expected;
            std::printf("RESIDUE %u %s\n", mode[r], matched ? "PASS" : "FAIL");
            ok &= matched;
        }
        for (unsigned r = 0; r < paths; ++r) {
            select_path(r);
            upload(gpu, 3, d);
            gpu.set_multiplicand(r, r);
            gpu.mul(3, r);
            bool matched = read_reg(gpu, 3) == product;
            std::printf("PRODUCT %u %s\n", mode[r], matched ? "PASS" : "FAIL");
            ok &= matched;
        }
        return ok ? 0 : 3;
    } catch (const std::exception &e) {
        std::fprintf(stderr, "benchmark failed: %s\n", e.what());
        return 2;
    }
}
