#include "inputs.h"

// Compare the whole transfer, signed-digit decoding and GMP export.
// Keep the register contents identical and alternate the direction of each pair.
int main() try {
    std::setvbuf(stdout, nullptr, _IONBF, 0);
    const fs::path work = "../cpu-dwt/checked-15607";
    engine_gpu_flat gpu(exponent, 4, 0, false);
    const Big x = read_value(work / "end-x.bin");
    const Big d = read_value(work / "end-d.bin");
    upload(gpu, 0, x);
    upload(gpu, 1, d);
    gpu.sync();
    for (unsigned i = 0; i < 4; ++i) {
        const unsigned reg = i % 2;
        for (unsigned j = 0; j < 2; ++j) {
            gpu.compare_original = (i + j) % 2 == 0;
            const auto start = Clock::now();
            const Big result = read_reg(gpu, reg);
            const double elapsed = std::chrono::duration<double>(Clock::now() - start).count();
            if (result != (reg ? d : x)) throw std::runtime_error("register mismatch");
            std::printf("PASS %u %s %.6f\n", reg, gpu.compare_original ? "original" : "checked", elapsed);
            std::this_thread::sleep_for(std::chrono::milliseconds(300));
        }
    }
    gpu.compare_original = false;
    gpu.simulate_short_read = true;
    try {
        read_reg(gpu, 0);
        throw std::runtime_error("missed unread field word");
    } catch (const std::runtime_error& ex) {
        if (std::string(ex.what()) != "invalid downloaded field word") throw;
        std::puts("PASS simulated unread final word");
    }
} catch (const std::exception& ex) {
    std::fprintf(stderr, "transfer check failed: %s\n", ex.what());
    return 2;
}
