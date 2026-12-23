#include "inputs.h"
#include "recode.h"
#include <array>
#include <string_view>

void rest(engine_gpu_flat& gpu, Clock::time_point start) {
    gpu.sync();
    std::this_thread::sleep_for(3 * (Clock::now() - start));
}

Big fold(engine_gpu_flat& gpu, const size_t *regs, bool optimized) {
    const size_t total = regs[0], tmp = regs[5];
    auto multiply = [&](size_t dest, size_t src) {
        gpu.set_multiplicand(tmp, src);
        gpu.mul(dest, tmp);
    };
    auto start = Clock::now();
    if (optimized) {
        unsigned count = 0;
        auto throttle = [&] {
            if (++count % 4 != 0) return;
            rest(gpu, start);
            start = Clock::now();
        };
        joint_power([&](unsigned d, unsigned s) { gpu.copy(regs[d], regs[s]); },
                    [&](unsigned d, unsigned s) { multiply(regs[d], regs[s]); throttle(); },
                    [&](unsigned r) { gpu.square_mul(regs[r]); throttle(); });
        rest(gpu, start);
        return read_reg(gpu, regs[1]);
    }
    // U1 U3^3 U5^5 U7^7 = S0 (S1 S2 S3)^2 for descending suffixes S.
    gpu.copy(total, regs[4]);
    for (unsigned b = 3; b > 0; --b) {
        multiply(regs[b], regs[b+1]);
        if (b > 1) multiply(total, regs[b]);
    }
    gpu.square_mul(total);
    multiply(total, regs[1]);
    rest(gpu, start);
    return read_reg(gpu, total);
}

void check_binary(engine_gpu_flat& gpu, const Big& seed, const Big& power, const Big& expected) {
    upload(gpu, 0, seed);
    gpu.set_multiplicand(1, 0);
    const int high = int(mpz_sizeinbase(power.get_mpz_t(), 2)) - 1;
    auto start = Clock::now();
    for (int bit = high - 1; bit >= 0; --bit) {
        gpu.square_mul(0);
        if (mpz_tstbit(power.get_mpz_t(), bit)) gpu.mul(0, 1);
        if (bit % 4 == 0) {
            rest(gpu, start);
            start = Clock::now();
        }
    }
    expect(gpu, 0, expected, "bucket fold equals ordinary binary powering");
}

int main(int argc, char** argv) try {
    std::setvbuf(stdout, nullptr, _IONBF, 0);
    const bool simple = argc == 2 && std::string_view(argv[1]) == "powers";
    const bool optimized = simple || (argc == 2 && std::string_view(argv[1]) == "recode");
    if (argc != 1 && !optimized) throw std::invalid_argument("expected optional recode or powers");
    const Big e = stage_one(exponent, 2000000);
    std::vector<unsigned> digits(block);
    Big power = 0;
    for (unsigned j = 0; j < block;) {
        if (!mpz_tstbit(e.get_mpz_t(), j)) {
            ++j;
            continue;
        }
        const Big shifted = e >> j;
        const unsigned d = unsigned(shifted.get_ui() & 7);
        digits[j] = (d+1) / 2;
        power += Big(d) << j;
        j += 3;
    }
    if (power == 0 || (e - power) % (Big(1) << block) != 0)
        throw std::runtime_error("window ledger mismatch");
    if (optimized) {
        digits = recode(e, 0, block);
        Big reconstructed = 0;
        for (unsigned j = 0; j < block; ++j)
            reconstructed += Big(coefficients[digits[j]]) << j;
        if (reconstructed != power) throw std::runtime_error("recoded exponent mismatch");
    }
    std::cout << "POWER " << power.get_str(16) << " of " << mpz_sizeinbase(e.get_mpz_t(), 2) << " bits\n";
    const fs::path src = "..";
    const Big seed = simple ? Big(2) : read_value(src / "idle-stream/gmp-15543.bin");
    const fs::path check = src / "cpu-dwt/checked-15607";
    engine_gpu_flat gpu(exponent, 6, 0, false);

    upload(gpu, 0, seed);
    if (!optimized) {
        gpu.series(0, 1, block, 1, 1, true);
        expect(gpu, 0, read_value(check / "end-x.bin"), "baseline residue");
        upload(gpu, 0, seed);
    }
    std::array<size_t, 6> regs;
    gpu.collect(digits, regs.data());
    for (unsigned b = 1; b <= 4; ++b) {
        Big weight = 0;
        for (unsigned j = 0; j < block; ++j)
            if (digits[j] == b) mpz_setbit(weight.get_mpz_t(), j);
        std::cout << "BUCKET " << b << " register " << regs[b] << " weight " << weight.get_str(16) << '\n';
        if (simple || weight == 0) {
            expect(gpu, regs[b], Big(1) << mpz_fdiv_ui(weight.get_mpz_t(), exponent), "individual bucket");
        }
    }
    if (simple) {
        const Big end = Big(1) << block;
        expect(gpu, regs[0], Big(1) << mpz_fdiv_ui(end.get_mpz_t(), exponent), "squaring chain");
        const Big value = fold(gpu, regs.data(), true);
        const unsigned long bit = mpz_fdiv_ui(power.get_mpz_t(), exponent);
        if (value != (Big(1) << bit)) {
            std::cout << "expected bit " << bit << " got " << mpz_scan1(value.get_mpz_t(), 0)
                      << " popcount " << mpz_popcount(value.get_mpz_t()) << '\n';
            throw std::runtime_error("power-of-two fold mismatch");
        }
        std::puts("PASS power-of-two fold");
        return 0;
    }
    expect(gpu, regs[0], read_value(check / "end-x.bin"), "collected residue");
    // Only the residue and spare are needed for the Gerbicz product here.
    upload(gpu, regs[5], read_value(src / "idle-stream/gmp-product-15543.bin"));
    gpu.set_multiplicand(regs[0], regs[0]);
    gpu.mul(regs[5], regs[0]);
    expect(gpu, regs[5], read_value(check / "end-d.bin"), "collected Gerbicz product");
    const Big pooled = fold(gpu, regs.data(), optimized);
    check_binary(gpu, seed, power, pooled);
    std::printf("PASS all checks at 15607\n");
} catch (const std::exception& ex) {
    std::fprintf(stderr, "capture check failed: %s\n", ex.what());
    return 2;
}
