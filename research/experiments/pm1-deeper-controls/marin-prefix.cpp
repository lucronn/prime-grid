#define CL_TARGET_OPENCL_VERSION 120
#include "marin/engine_gpu.h"
#include <openssl/sha.h>
#include <chrono>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <vector>

int main(int argc, char **argv) {
    if (argc != 2) return 2;
    const std::string bits(argv[1]);
    if (bits.size() != 40 || bits.front() != '1' || bits.find_first_not_of("01") != std::string::npos) return 2;
    constexpr uint32_t p = 344700023;
    using Clock = std::chrono::steady_clock;
    std::setvbuf(stdout, nullptr, _IONBF, 0);
    mpz_t residue;
    mpz_init(residue);
    try {
        engine_gpu_flat gpu(p, 4, 0, true);
        gpu.set(0, 1);
        gpu.sync();
        gpu.get_mpz(residue, 0);
        if (mpz_cmp_ui(residue, 1)) throw std::runtime_error("GPU seed differs from 1");
        unsigned done = 0;
        std::vector<unsigned char> data((p + 7U) / 8U);
        mpz_t modulus;
        mpz_init_set_ui(modulus, 1);
        mpz_mul_2exp(modulus, modulus, p);
        mpz_sub_ui(modulus, modulus, 1);
        for (const unsigned endpoint : {30U, 32U, 40U}) {
            const auto start = Clock::now();
            for (unsigned i = done; i < endpoint; ++i)
                gpu.square_mul(0, bits[i] == '1' ? 3 : 1);
            gpu.sync();
            const double seconds = std::chrono::duration<double>(Clock::now() - start).count();
            gpu.get_mpz(residue, 0);
            if (mpz_sgn(residue) < 0 || mpz_cmp(residue, modulus) >= 0)
                throw std::runtime_error("noncanonical GPU residue");
            const size_t bytes = (mpz_sizeinbase(residue, 2) + 7) / 8;
            std::fill(data.begin(), data.end(), 0);
            mpz_export(data.data() + data.size() - bytes, nullptr, 1, 1, 1, 0, residue);
            unsigned char hash[SHA256_DIGEST_LENGTH];
            SHA256(data.data(), data.size(), hash);
            std::printf("PREFIX %u %.6f %016lX ", endpoint, seconds, mpz_get_ui(residue));
            for (auto octet : hash) std::printf("%02x", octet);
            std::putchar('\n');
            done = endpoint;
        }
        mpz_clear(modulus);
    } catch (const std::exception &error) {
        std::fprintf(stderr, "%s\n", error.what());
        return 1;
    }
    mpz_clear(residue);
}
