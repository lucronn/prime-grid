// Minimal Marin engine probe for the same square and subtract used in PrMers LL.
#define CL_TARGET_OPENCL_VERSION 120
#include "marin/engine_gpu.h"

#include <array>
#include <chrono>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

using Clock = std::chrono::steady_clock;
static constexpr uint32_t exponent = 344700023;

static double elapsed(Clock::time_point start) {
    return std::chrono::duration<double>(Clock::now() - start).count();
}

static void load_expected(mpz_t &value, const std::filesystem::path &dir, unsigned step) {
    // These scratch files are canonical, unsigned, big-endian residues.
    const auto path = dir / ("expected-" + std::to_string(step) + ".bin");
    std::ifstream file(path, std::ios::binary | std::ios::ate);
    if (!file || file.tellg() != (exponent + 7) / 8) throw std::runtime_error("expected file length");
    std::vector<unsigned char> data(static_cast<size_t>(file.tellg()));
    file.seekg(0);
    if (!file.read(reinterpret_cast<char *>(data.data()), data.size())) {
        throw std::runtime_error("expected file read");
    }
    mpz_import(value, data.size(), 1, 1, 1, 0, data.data());
}

int main(int argc, char **argv) {
    if (argc != 2 && argc != 4) return 2;
    std::setvbuf(stdout, nullptr, _IONBF, 0);
    const char *op = "engine constructor";
    try {
        const auto start = Clock::now();
        const unsigned registers = std::getenv("PRMERS_PROBE_FOUR_REGS") ? 4 : 3;
        std::printf("M%u backend=Marin transform_words=%zu registers=%u\n",
                    exponent, ibdwt::transform_size(exponent), registers);
        engine_gpu_flat gpu(exponent, registers, 0, true);
        gpu.sync();
        std::printf("setup_seconds=%.6f\n", elapsed(start));
        mpz_t expected, got;
        mpz_inits(expected, got, nullptr);

        op = "set 4 and synchronize";
        gpu.set(0, 4);
        gpu.sync();
        op = "seed readback";
        gpu.get_mpz(got, 0);
        if (mpz_cmp_ui(got, 4) != 0) {
            std::printf("native seed readback low64=%016lX bits=%zu\n",
                        mpz_get_ui(got), mpz_sizeinbase(got, 2));
            mpz_set_ui(expected, 4);
            op = "set_mpz fallback and readback";
            gpu.set_mpz(0, expected);
            gpu.sync();
            gpu.get_mpz(got, 0);
            std::printf("set_mpz seed readback low64=%016lX bits=%zu\n",
                        mpz_get_ui(got), mpz_sizeinbase(got, 2));
            if (mpz_cmp_ui(got, 4) != 0) throw std::runtime_error("seed differs from 4");
        }
        std::puts("CPU match seed=4");

        if (argc == 4) {
            const unsigned first = std::stoul(argv[2]);
            const unsigned last = std::stoul(argv[3]);
            if (first >= last || last > exponent - 2) throw std::runtime_error("invalid LL interval");
            load_expected(expected, argv[1], first);
            op = "upload native initial residue";
            gpu.set_mpz(0, expected);
            gpu.sync();
            gpu.get_mpz(got, 0);
            if (mpz_cmp(got, expected) != 0) throw std::runtime_error("native start upload mismatch");
            std::printf("full matched native start LL(%u) low64=%016lX\n", first, mpz_get_ui(got));
            load_expected(expected, argv[1], last);
            const auto run = Clock::now();
            double warm = 0;
            for (unsigned i = first; i < last;) {
                const unsigned size = i == first ? 16 : (i == first + 16 ? 128 : 256);
                const unsigned stop = std::min(last, i + size);
                const auto begin = Clock::now();
                op = "queued long LL group and synchronization";
                for (unsigned s = i; s < stop; ++s) {
                    gpu.square_mul(0);
                    gpu.sub(0, 2);
                }
                gpu.sync();
                const double seconds = elapsed(begin);
                if (i == first) warm = seconds;
                std::printf("LL group %u..%u seconds=%.6f ms_per_step=%.3f\n",
                            i + 1, stop, seconds, seconds * 1000 / (stop - i));
                i = stop;
            }
            const double total = elapsed(run);
            op = "full native endpoint readback and comparison";
            gpu.get_mpz(got, 0);
            const bool match = mpz_cmp(got, expected) == 0;
            std::printf("LL(%u) steps=%u run_seconds=%.6f all_ms_per_step=%.3f "
                        "warm_ms_per_step=%.3f low64=%016lX native_full_match=%d\n",
                        last, last - first, total, 1000 * total / (last - first),
                        last - first > 16 ? 1000 * (total - warm) / (last - first - 16) : 0,
                        mpz_get_ui(got), match);
            if (!match) throw std::runtime_error("full native endpoint mismatch");
            mpz_clears(expected, got, nullptr);
            return 0;
        }

        if (std::getenv("PRMERS_PROBE_DENSE_ONLY")) {
            op = "load step-48 dense state";
            load_expected(expected, argv[1], 48);
            gpu.set_mpz(0, expected);
            gpu.sync();
            gpu.get_mpz(got, 0);
            if (mpz_cmp(got, expected) != 0) throw std::runtime_error("dense seed upload mismatch");
            mpz_t modulus, high;
            mpz_inits(modulus, high, nullptr);
            mpz_setbit(modulus, exponent);
            mpz_sub_ui(modulus, modulus, 1);
            for (unsigned step = 49; step <= 52; ++step) {
                op = "synchronized dense square";
                const auto t0 = Clock::now();
                gpu.square_mul(0);
                gpu.sync();
                const auto t1 = Clock::now();
                gpu.sub(0, 2);
                gpu.sync();
                const auto t2 = Clock::now();
                op = "dense LL readback";
                gpu.get_mpz(got, 0);
                mpz_mul(expected, expected, expected);
                mpz_fdiv_q_2exp(high, expected, exponent);
                mpz_fdiv_r_2exp(expected, expected, exponent);
                mpz_add(expected, expected, high);
                mpz_sub_ui(expected, expected, 2);
                if (mpz_cmp(expected, modulus) >= 0) mpz_sub(expected, expected, modulus);
                if (mpz_sgn(expected) < 0) mpz_add(expected, expected, modulus);
                const bool match = mpz_cmp(got, expected) == 0;
                std::printf("LL(%u) dense_square_ms=%.3f subtract_ms=%.3f low64=%016lX full_match=%d\n",
                            step, std::chrono::duration<double, std::milli>(t1 - t0).count(),
                            std::chrono::duration<double, std::milli>(t2 - t1).count(),
                            mpz_get_ui(got), match);
                if (!match) throw std::runtime_error("dense iteration mismatch");
            }
            mpz_clears(modulus, high, expected, got, nullptr);
            return 0;
        }

        op = "first square and synchronize";
        std::puts("begin square(4)");
        const auto first_square = Clock::now();
        gpu.square_mul(0);
        gpu.sync();
        std::printf("first_square_seconds=%.6f\n", elapsed(first_square));
        op = "first square readback";
        gpu.get_mpz(got, 0);
        if (mpz_cmp_ui(got, 16) != 0) throw std::runtime_error("square differs from 16");
        std::puts("CPU match first_square=16");
        op = "first subtraction and synchronize";
        gpu.sub(0, 2);
        gpu.sync();
        op = "first LL readback";
        gpu.get_mpz(got, 0);
        if (mpz_cmp_ui(got, 14) != 0) throw std::runtime_error("LL(1) differs from 14");
        std::puts("CPU match LL(1)=14");
        mpz_set_ui(expected, 14);

        unsigned first = 1;
        for (unsigned stop : std::array<unsigned, 6>{8, 16, 24, 32, 40, 48}) {
            std::printf("begin group %u..%u\n", first + 1, stop);
            op = "LL group and synchronize";
            const auto group = Clock::now();
            for (unsigned step = first; step < stop; ++step) {
                gpu.square_mul(0);
                gpu.sub(0, 2);
            }
            gpu.sync();
            const double seconds = elapsed(group);
            op = "group readback";
            gpu.get_mpz(got, 0);
            if (stop <= 24) {
                for (unsigned step = first; step < stop; ++step) {
                    mpz_mul(expected, expected, expected);
                    mpz_sub_ui(expected, expected, 2);
                }
            } else {
                op = "load reference residue";
                load_expected(expected, argv[1], stop);
            }
            std::printf("LL(%u) group_steps=%u seconds=%.6f ms_per_step=%.3f "
                        "low64=%016lX bits=%zu full_match=%d\n", stop, stop - first,
                        seconds, seconds * 1000 / (stop - first), mpz_get_ui(got),
                        mpz_sizeinbase(got, 2), mpz_cmp(got, expected) == 0);
            if (mpz_cmp(got, expected) != 0) throw std::runtime_error("GPU and CPU residues differ");
            first = stop;
        }
        mpz_clears(expected, got, nullptr);
        return 0;
    } catch (const std::exception &err) {
        std::fprintf(stderr, "failed during %s: %s\n", op, err.what());
        return 1;
    }
}
