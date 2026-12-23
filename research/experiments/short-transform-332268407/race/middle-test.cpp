#include "inputs.h"
#include <algorithm>

// Interleave both transforms on equal dense data. Compare the 16M canonical
// field elements directly, including after independent inverse transforms.
int main() {
    std::setvbuf(stdout, nullptr, _IONBF, 0);
    engine_gpu_flat gpu(exponent, 4, 0, false);
    auto device = gpu.raw();
    auto pair = [&] (bool inverse, unsigned rounds, unsigned order) {
        for (unsigned pass = 0; pass < 2; ++pass) {
            unsigned path = pass ^ order;
            auto start = Clock::now();
            for (unsigned j = 0; j < rounds; ++j) device->middle(path, inverse, path == 1);
            gpu.sync();
            double ms = std::chrono::duration<double,std::milli>(Clock::now()-start).count();
            if (rounds > 1)
                std::printf("STAGE %u %u %.6f\n", unsigned(inverse), path, ms / rounds);
            std::this_thread::sleep_for(std::chrono::milliseconds(110));
        }
    };
    auto equal = [&](const char* stage) {
        std::vector<uint64> lhs(short_n), rhs(short_n);
        device->read_reg(lhs.data(), 0);
        device->read_reg(rhs.data(), 1);
        auto pos = std::mismatch(lhs.begin(), lhs.end(), rhs.begin()).first - lhs.begin();
        if (pos != short_n) {
            std::printf("FAIL %s at %zu expected %llu got %llu\n", stage, size_t(pos), lhs[pos], rhs[pos]);
            std::exit(2);
        }
        std::printf("PASS %s %zu\n", stage, short_n);
    };
    {
        std::vector<uint64> samples(short_n);
        uint64 word = 1;
        for (size_t j = 0; j < short_n; ++j) {
            word ^= word << 13;
            word ^= word >> 7;
            word ^= word << 17;
            samples[j] = word % MOD_P;
        }
        for (size_t j = 0; j < 1024; ++j) samples[j] = j % 2 ? MOD_P-1 : 0;
        for (size_t j = 0; j < 2; ++j) device->write_reg(samples.data(), j);
    }
    pair(false,1,0);
    equal("forward");
    pair(true,1,0);
    equal("backward");
    for (unsigned r = 0; r < 10; ++r) {
        pair(false, 5, r%2);
        pair(true, 5, 1-r%2);
    }
    equal("51-roundtrips");
}
