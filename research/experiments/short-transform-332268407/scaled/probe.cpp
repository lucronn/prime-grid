// Bounded comparison of Marin transforms at the 100-million-digit target.
#define CL_TARGET_OPENCL_VERSION 120
#include "marin/engine_gpu.h"
#include <gmpxx.h>
#include <charconv>
#include <chrono>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <thread>

using Clock = std::chrono::steady_clock;
using Big = mpz_class;
namespace fs = std::filesystem;
constexpr uint32_t exponent = 332268407;
constexpr size_t bytes = (exponent + 7) / 8;
constexpr size_t short_n = 1u << 24;
constexpr unsigned block = 64, phase = exponent % block;
constexpr unsigned interval = 2048, first_proof = (exponent + 127) / 128;
static_assert(phase != 0 && interval % block == 0);

unsigned bit_at(size_t i, size_t n) {
    return unsigned((uint64_t(exponent) * i + n - 1) / n);
}

Big read_value(const fs::path& path) {
    if (fs::file_size(path) != bytes) throw std::runtime_error("unexpected residue length");
    std::vector<uint8_t> data(bytes);
    std::ifstream f(path, std::ios::binary);
    if (!f.read(reinterpret_cast<char*>(data.data()), data.size())) throw std::runtime_error("residue read failed");
    Big value;
    mpz_import(value.get_mpz_t(), bytes, 1, 1, 0, 0, data.data());
    return value;
}

void save(const fs::path& path, const Big& value) {
    std::vector<uint8_t> data(bytes);
    const size_t length = value == 0 ? 0 : (mpz_sizeinbase(value.get_mpz_t(), 2) + 7) / 8;
    if (length > bytes) throw std::runtime_error("noncanonical output");
    size_t written = 0;
    mpz_export(data.data() + bytes - length, &written, 1, 1, 0, 0, value.get_mpz_t());
    if (written != length) throw std::runtime_error("invalid GMP export");
    if (fs::exists(path)) {
        if (read_value(path) != value) throw std::runtime_error("previous endpoint differs");
        return;
    }
    const fs::path partial = path.string() + ".pending";
    std::ofstream out(partial, std::ios::binary);
    out.write(reinterpret_cast<char*>(data.data()), data.size());
    out.close();
    if (!out) throw std::runtime_error("endpoint write failed");
    fs::rename(partial, path);
}

// The stock get_mpz export and this direct upload use separate bit packers.
void upload(engine_gpu_flat& gpu, size_t reg, const Big& value) {
    if (value < 0 || mpz_sizeinbase(value.get_mpz_t(), 2) > exponent)
        throw std::runtime_error("input out of range");
    std::vector<uint64_t> limbs((exponent + 63) / 64 + 1);
    size_t count = 0;
    mpz_export(limbs.data(), &count, -1, sizeof(uint64_t), 0, 0, value.get_mpz_t());
    const size_t n = gpu.get_size();
    std::vector<uint64_t> digits(n);
    unsigned bit = 0;
    for (size_t i = 0; i < n; ++i) {
        const unsigned next = bit_at(i + 1, n), w = next - bit, shift = bit % 64;
        uint64_t part = limbs[bit / 64] >> shift;
        if (shift + w > 64) part |= limbs[bit / 64 + 1] << (64 - shift);
        digits[i] = (part & ((1u << w) - 1)) | (uint64_t(w) << 32);
        bit = next;
    }
    gpu.set(reg, digits.data());
}

Big read_reg(engine_gpu_flat& gpu, size_t reg) {
    Big x;
    mpz_t raw;
    mpz_init(raw);
    try {
        gpu.get_mpz(raw, reg);
        mpz_swap(x.get_mpz_t(), raw);
    } catch (...) {
        mpz_clear(raw);
        throw;
    }
    mpz_clear(raw);
    return x;
}

void expect(engine_gpu_flat& gpu, size_t reg, const Big& value, const char* label) {
    if (read_reg(gpu, reg) != value) throw std::runtime_error(std::string("full mismatch at ") + label);
    std::printf("PASS %s\n", label);
}

Big near_half_input() {
    // Each unsigned digit is one below half the short-transform radix.
    // Its complement supplies a dense negative factor after recentering.
    std::vector<uint64_t> words((exponent + 63) / 64 + 1);
    unsigned bit = 0;
    for (size_t i = 0; i < short_n; ++i) {
        const unsigned next = bit_at(i + 1, short_n), w = next - bit, shift = bit % 64;
        const uint64_t digit = (1ul << (w - 1)) - 1;
        words[bit / 64] |= digit << shift;
        if (shift + w > 64) words[bit / 64 + 1] |= digit >> (64 - shift);
        bit = next;
    }
    Big value;
    mpz_import(value.get_mpz_t(), words.size(), -1, sizeof(uint64_t), 0, 0, words.data());
    return value;
}

unsigned number(const char* text) {
    unsigned v = 0;
    const auto end = text + std::strlen(text);
    const auto result = std::from_chars(text, end, v);
    if (result.ec != std::errc{} || result.ptr != end)
        throw std::invalid_argument("invalid step or block count");
    return v;
}

// Limit queued work in both modes. Only the original advance mode inserts sleeps.
void square_group(engine_gpu_flat& gpu, size_t reg, unsigned count, bool throttle, unsigned final_scale = 1) {
    while (count > 0) {
        const unsigned span = std::min(count, 8u);
        const auto start = Clock::now();
        for (unsigned j = 1; j <= span; ++j) gpu.square_mul(reg, j == count ? final_scale : 1);
        gpu.sync();
        if (throttle) std::this_thread::sleep_for(4 * (Clock::now() - start));
        count -= span;
    }
}

void checked_segment(engine_gpu_flat& gpu, const fs::path& work, unsigned base, unsigned end,
                     unsigned compare_at, bool throttle, bool gmp_control = false) {
    for (unsigned start = base; start < end; start += block) {
        unsigned done = start;
        if (start < compare_at && compare_at <= start + block) {
            square_group(gpu, 0, compare_at - start, throttle);
            expect(gpu, 0, read_value(work / ("prp-live-" + std::to_string(compare_at) + ".bin")),
                   "released client's live residue");
            done = compare_at;
        }
        square_group(gpu, 0, start + block - done, throttle);
        // Snapshot the cumulative product before folding in the final residue.
        if (start + block == end) gpu.copy(3, 1);
        gpu.set_multiplicand(2, 0);
        gpu.mul(1, 2);
        gpu.sync();
        if (gmp_control && start + block == 15543) {
            expect(gpu, 0, read_value(work / "gmp-15543.bin"), "GMP residue");
            expect(gpu, 1, read_value(work / "gmp-product-15543.bin"), "GMP product");
        }
    }
    // D_new = D_old^(2^B) * 3^(2^(p mod B)), the released client's base-3 identity.
    square_group(gpu, 3, block - phase, throttle, 3);
    square_group(gpu, 3, phase, throttle);
    const Big verified_product = read_reg(gpu, 1);
    expect(gpu, 3, verified_product, "cumulative base-3 Gerbicz identity");
    const Big residue = read_reg(gpu, 0);
    if (residue <= 0 || verified_product <= 0) throw std::runtime_error("invalid endpoint pair");
    const std::string to = std::to_string(end) + ".bin";
    save(work / ("segment-" + to), residue);
    save(work / ("segment-product-" + to), verified_product);
    std::printf("PASS checked segment %u..%u\n", base, end);
}

void advance(const fs::path& work, std::string input, unsigned base, unsigned blocks, unsigned compare_at,
             bool stream = false, bool gmp_control = false) {
    if (base > exponent || base % block != phase || blocks == 0 || blocks > (exponent - base) / block)
        throw std::runtime_error("segment must start and finish at real Gerbicz boundaries");
    const unsigned end = base + blocks * block;
    if (compare_at && !(base < compare_at && compare_at <= end))
        throw std::runtime_error("comparison step outside segment");
    if (input != "native" && input != "portable") throw std::invalid_argument("invalid anchor type");
    const std::string prefix = input == "native" ? "prp-verified-" : "segment-";
    const std::string from = std::to_string(base) + ".bin";
    const Big seed = read_value(work / (prefix + from));
    const Big product = read_value(work / (prefix + "product-" + from));
    const Big m = (Big(1) << exponent) - 1;
    if (seed <= 0 || seed >= m || product <= 0 || product >= m)
        throw std::runtime_error("invalid anchor pair");
    engine_gpu_flat gpu(exponent, 4, 0, false);
    if (gpu.get_size() != short_n) throw std::runtime_error("expected the short transform");
    upload(gpu, 0, seed);
    upload(gpu, 1, product);
    expect(gpu, 0, seed, "restored residue");
    expect(gpu, 1, product, "restored Gerbicz product");

    if (!stream) return checked_segment(gpu, work, base, end, compare_at, true);
    // R0 and R1 remain live across acknowledgements. Export never aliases the device registers.
    for (unsigned start = base; start < end; start += interval) {
        checked_segment(gpu, work, start, start + interval, 0, false, gmp_control);
        std::string command;
        if (!std::getline(std::cin, command) || std::cin.eof() || command != "continue") break;
    }
}

int main(int argc, char** argv) {
    std::setvbuf(stdout, nullptr, _IONBF, 0);
    try {
        if ((argc == 5 || argc == 6) && std::string(argv[2]) == "stream") {
            const unsigned base = number(argv[3]), end = number(argv[4]);
            if (base < 15479 || end <= base || end >= first_proof || (end - base) % interval != 0)
                throw std::invalid_argument("invalid stream interval or proof boundary");
            const bool gmp_control = argc == 6;
            if (gmp_control && (base != 15479 || std::string(argv[5]) != "gmp-control"))
                throw std::invalid_argument("GMP control requires stream from 15479");
            advance(argv[1], "portable", base, (end - base) / block, 0, true, gmp_control);
            return 0;
        }
        if ((argc == 6 || argc == 7) && std::string(argv[2]) == "advance") {
            advance(argv[1], argv[3], number(argv[4]), number(argv[5]), argc == 7 ? number(argv[6]) : 0);
            return 0;
        }
        if (argc != 3) return 2;
        const fs::path work = argv[1];
        const std::string id = argv[2];
        if (id != "scaled") throw std::runtime_error("invalid variant");
        const Big modulus = (Big(1) << exponent) - 1;
        const Big anchor = read_value(work / "prp-verified-4151.bin");
        if (anchor <= 0 || anchor >= modulus) throw std::runtime_error("invalid anchor");
        engine_gpu_flat gpu(exponent, 4, 0, false);
        const size_t wanted = (id == "stock") ? 20971520 : short_n;
        if (gpu.get_size() != wanted) throw std::runtime_error("unexpected transform length");
        std::printf("variant=%s words=%zu\n", id.c_str(), gpu.get_size());

        upload(gpu, 0, modulus - 1);
        expect(gpu, 0, modulus - 1, "M-1 upload");
        gpu.square_mul(0);
        expect(gpu, 0, Big(1), "(M-1)^2");

        const Big half = near_half_input();
        const Big square = (half * half) % modulus;
        const Big triple = (3 * square) % modulus;
        upload(gpu, 0, half);
        gpu.square_mul(0, 3);
        expect(gpu, 0, triple, "dense positive square times 3");
        upload(gpu, 0, half);
        upload(gpu, 1, modulus - half);
        gpu.set_multiplicand(2, 1);
        gpu.mul(0, 2, 3);
        expect(gpu, 0, (modulus - triple) % modulus, "dense negative product times 3");

        upload(gpu, 0, anchor);
        expect(gpu, 0, anchor, "production checkpoint upload");
        gpu.copy(1, 0);
        for (unsigned i = 1; i <= 4; ++i) {
            gpu.square_mul(0);
            if (i == 1 || i == 4) {
                expect(gpu, 0, read_value(work / ("gmp-after-" + std::to_string(i) + ".bin")), "GMP checkpoint square");
            }
        }
        for (unsigned i = 4; i < 16; ++i) gpu.square_mul(0);
        gpu.sync();
        // D = x_0*x_16*...*x_112. The exact check is D^(2^16)*x_0 == D*x_128.
        for (unsigned i = 16; i < 128; i += 16) {
            gpu.set_multiplicand(2, 0);
            gpu.mul(1, 2);
            gpu.sync();
            std::this_thread::sleep_for(std::chrono::seconds(2));
            const auto start = Clock::now();
            for (unsigned j = 0; j < 16; ++j) gpu.square_mul(0);
            gpu.sync();
            const double ms = std::chrono::duration<double, std::milli>(Clock::now() - start).count();
            std::printf("TIMING %u %.4f\n", i + 16, ms / 16);
        }
        gpu.copy(3, 1);
        for (unsigned j = 0; j < 16; ++j) gpu.square_mul(3);
        upload(gpu, 2, anchor);
        gpu.set_multiplicand(2, 2);
        gpu.mul(3, 2);
        gpu.set_multiplicand(2, 0);
        gpu.mul(1, 2);
        expect(gpu, 1, read_reg(gpu, 3), "Gerbicz product identity over 128 steps");
        expect(gpu, 0, read_value(work / "prp-verified-4279.bin"), "released step 4279");
        std::puts("PASS scaled step 4279");
    } catch (const std::exception& e) {
        std::fprintf(stderr, "%s\n", e.what());
        return 1;
    }
}
