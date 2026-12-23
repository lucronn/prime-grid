// Checked base-3 segments of M332268407, using PRPLL for the arithmetic.
#include "Args.h"
#include "Gpu.h"
#include "TrigBufCache.h"

#include <algorithm>
#include <bit>
#include <charconv>
#include <chrono>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <thread>

namespace {
constexpr unsigned exponent = 332268407;
constexpr unsigned block = 64, phase = exponent % block, interval = 2048;
constexpr unsigned origin = 15479, firstProof = (exponent + 127) / 128;
constexpr size_t wordCount = (exponent + 31) / 32, bytes = (exponent + 7) / 8;
using Clock = std::chrono::steady_clock;
static_assert(std::endian::native == std::endian::little && phase == 55);

unsigned number(std::string_view s) {
    unsigned value = 0;
    const auto end = s.data() + s.size();
    const auto result = std::from_chars(s.data(), end, value);
    if (result.ec != std::errc{} || result.ptr != end) throw std::invalid_argument("invalid count");
    return value;
}

void validate(const Words& words) {
    constexpr u32 top = (1u << (exponent % 32)) - 1;
    if (words.size() != wordCount || words.back() > top ||
        std::all_of(words.begin(), words.end(), [](u32 w) { return w == 0; }) ||
        (words.back() == top && std::all_of(words.begin(), words.end() - 1,
                                             [](u32 w) { return w == UINT32_MAX; })))
        throw std::runtime_error("noncanonical or zero register");
}

Words loadValue(const fs::path& name) {
    Words words(wordCount);
    auto* data = reinterpret_cast<char*>(words.data());
    std::ifstream file(name, std::ios::binary);
    if (fs::file_size(name) != bytes || !file.read(data, bytes))
        throw std::runtime_error("failed to read " + name.string());
    std::reverse(data, data + bytes);
    validate(words);
    return words;
}

void saveValue(const fs::path& name, Words& words) {
    if (fs::exists(name)) {
        if (loadValue(name) != words) throw std::runtime_error("existing endpoint differs");
        return;
    }
    auto* data = reinterpret_cast<char*>(words.data());
    std::reverse(data, data + bytes);
    const fs::path partial = name.string() + ".pending";
    std::ofstream file(partial, std::ios::binary);
    file.write(data, bytes);
    file.close();
    if (!file) throw std::runtime_error("failed to save register");
    fs::rename(partial, name);
}

void expect(const Words& seen, const Words& expected, const char* label) {
    if (seen != expected) throw std::runtime_error(std::string("mismatch in ") + label);
    std::printf("PASS %s\n", label);
}
} // namespace

#include "field.h"

struct CheckedBlock {
    Gpu& gpu;
    fs::path work;
    bool paced;
    static constexpr unsigned lanes = (1u<<23)/16;
    Buffer<u32> a{nullptr,&gpu.queue,lanes};
    Buffer<u32> b{nullptr,&gpu.queue,lanes};
    Buffer<u32> off{nullptr,&gpu.queue,lanes};
    Buffer<u32> stats{nullptr,&gpu.queue,2};

    static constexpr u32 groups = lanes / 32;
    Buffer<u32> weights{nullptr, &gpu.queue, product::length};
    Buffer<u32> left{nullptr, &gpu.queue, groups};
    Buffer<u32> right{nullptr, &gpu.queue, groups};
    Buffer<u32> output{nullptr, &gpu.queue, groups};
    Buffer<u32> productStats{nullptr, &gpu.queue, 2};

    void initProducts() {
        weights.write(product::weights());
        gpu.kfftP.setFixedArgs(3, a, weights, right);
        gpu.kCarryA.setFixedArgs(7, weights, output);
        gpu.kCarryM.setFixedArgs(7, weights, output);
    }

    void checkedMultiply(unsigned k) {
        // The staging register is free between synchronous checks. Keep
        // the left operand for recovery and the final Gerbicz identity.
        gpu.bufStage << gpu.bufCheck;
        productStats.zero();

        // Mirror Gpu::modMul, recording the two transforms separately.
        gpu.kfftP.setFixedArgs(5, right);
        gpu.fftP(gpu.buf1, gpu.bufData);
        gpu.fftMidIn(gpu.buf1);
        gpu.kfftP.setFixedArgs(5, left);
        gpu.kCarryA.setFixedArgs(5, off, productStats);
        gpu.mul(gpu.bufCheck, gpu.buf1, gpu.buf2, false);

        const auto counts = productStats.read();
        const u64 x = product::sum(left);
        const u64 y = product::sum(right);
        const u64 z = product::sum(output);
        const u64 diff = (z + product::q - x*y % product::q) % product::q;
        std::printf("PRODUCT step=%u x=%u y=%u z=%u diff=%u near_limit=%u\n",
                    k, u32(x), u32(y), u32(z), u32(diff), counts[1]);
        if (counts[0]) throw std::runtime_error("square parity applied to a product");
        if (!diff && !counts[1] && (x || y || z)) return;

        const auto expected = product::exact(gpu.readAndCompress(gpu.bufStage), gpu.readData());
#ifdef TEST_WRAP
        const mpz_class span = ((mpz_class(1) << 31) - 1) * ((mpz_class(1) << 61) - 1);
        const mpz_class modulus = (mpz_class(1) << exponent) - 1;
        const mpz_class damaged = (product::integer(expected) + span) % modulus;
        if (diff != 1879048448 || counts[1] || product::integer(gpu.readCheck()) != damaged)
            throw std::runtime_error("wrong injected wrap or syndrome");
        std::puts("PASS raw product differs from GMP by exactly one CRT modulus");
#endif
        gpu.writeIn(gpu.bufCheck, expected);
        expect(gpu.readCheck(), expected, "recovered product from GMP");
    }

    fs::path file(unsigned step, bool product, bool control = false) const {
        std::string stem = control ? "gmp-" : "segment-";
        if (product) stem += "product-";
        return work / (stem + std::to_string(step) + ".bin");
    }

    void restore(unsigned start) {
        if (gpu.useLongCarry || gpu.wantROE) throw std::runtime_error("unsupported carry path");
        off.write(std::vector<u32>(lanes,1u<<16));
        initProducts();
        const auto x = loadValue(file(start, false));
        const auto d = loadValue(file(start, true));
        gpu.writeIn(gpu.bufData, x);
        gpu.writeIn(gpu.bufCheck, d);
        expect(gpu.readData(), x, "restored residue");
        expect(gpu.readCheck(), d, "restored Gerbicz product");
    }

    void squares(Buffer<Word>& buf, unsigned count, bool tripleLast = false) {
        // Keep the leading transform live across queue drains, as in PRPLL.
        auto lead = Gpu::LEAD_NONE;
        auto begin = Clock::now();
        for (unsigned i = 1; i <= count; ++i) {
            const auto out = gpu.useLongCarry || i == count ? Gpu::LEAD_NONE : Gpu::LEAD_WIDTH;
            auto& prior = i%2 ? a : b;
            auto& next = i%2 ? b : a;
            if (i == count) {
                auto& finalCarry = tripleLast ? gpu.kCarryM : gpu.kCarryA;
                finalCarry.setFixedArgs(5,prior,stats);
            } else {
                gpu.kCarryFused.setFixedArgs(8,prior,next,stats);
            }
            gpu.square(buf, buf, lead, out, tripleLast && i == count);
            lead = out;
            if (i % 8 == 0 || i == count) {
                gpu.queue.finish();
                const auto duration = Clock::now() - begin;
                const double ms = std::chrono::duration<double, std::milli>(duration).count();
                if (paced) {
                    std::printf("ARITHMETIC 1 %u %.5f\n", (i-1) % 8 + 1, ms);
                    std::this_thread::sleep_for(3 * duration);
                }
                begin = Clock::now();
            }
        }
    }

    void segment(unsigned start, unsigned end, bool control) {
        // Transfers use bufAux. The unused asynchronous staging register
        // holds the product from just before the last update instead.
        stats.zero();
        for (unsigned k = start + block; k <= end; k += block) {
            squares(gpu.bufData, block);
            checkedMultiply(k);
            if (control && k == origin + block) {
                expect(gpu.readData(), loadValue(file(k, false, true)), "GMP residue");
                expect(gpu.readCheck(), loadValue(file(k, true, true)), "GMP product");
            }
        }
        // D_new = D_previous^(2^64) * 3^(2^55). Compare complete canonical
        // values on the host before making either register available.
        squares(gpu.bufStage, block - phase, true);
        squares(gpu.bufStage, phase);
        auto d = gpu.readCheck();
        validate(d);
        expect(gpu.readAndCompress(gpu.bufStage), d, "cumulative base-3 Gerbicz identity");
        auto x = gpu.readData();
        validate(x);
        auto counts = stats.read();
        std::printf("PARITY corrections=%u near_limit=%u\n",counts[0],counts[1]);
        if (counts[1]) throw std::runtime_error("coefficient near range limit, retry on 9M");
        saveValue(file(end, false), x);
        saveValue(file(end, true), d);
        std::printf("PASS checked segment %u..%u\n", start, end);
    }
};

int run(int argc, char** argv) {
    if (argc != 5 && argc != 6) throw std::invalid_argument("expected stream or advance");
    const bool stream = std::string_view(argv[2]) == "stream";
    const bool control = stream && argc == 6;
    if (!stream && (argc != 6 || std::string_view(argv[2]) != "advance" ||
                    std::string_view(argv[3]) != "portable"))
        throw std::invalid_argument("expected advance portable");
    const auto start = number(argv[stream ? 3 : 4]);
    const auto limit = number(argv[stream ? 4 : 5]);
    if (start < origin || start >= firstProof || start % block != phase ||
        (control && (start != origin || std::string_view(argv[5]) != "gmp-control")))
        throw std::invalid_argument("invalid start or control");
    if (stream ? (limit <= start || limit >= firstProof || ((limit - start) % interval && !(control && limit == origin + block)))
               : (!limit || limit > (firstProof - 1 - start) / block))
        throw std::invalid_argument("invalid length or proof boundary");
    const unsigned end = stream ? limit : start + limit * block;
    Args args;
    args.proofResultDir = args.proofToVerifyDir = args.cacheDir = ".";
    args.setDefaults();
    Context context(getDevice(args.device));
    Background background;
    TrigBufCache cache(&context);
    GpuCommon shared{&context, &args, &cache, &background};
    const FFTConfig plan{"1:512:8:1K:101"};
    if (plan.shape.size() != (1u<<23) || plan.maxExp() + (1u<<22) < exponent) throw std::runtime_error("transform too short");
    auto gpu = Gpu::make(exponent, shared, plan);
    CheckedBlock worker{*gpu, argv[1], !stream};
    worker.restore(start);
    for (unsigned k = start; k < end; k += interval) {
        worker.segment(k, stream ? std::min(k + interval, end) : end, control);
        if (!stream || k + interval >= end) break;
        std::string command;
        if (!std::getline(std::cin, command) || std::cin.eof() || command != "continue") break;
    }
    return 0;
}

int main(int argc, char** argv) {
    std::setvbuf(stdout, nullptr, _IONBF, 0);
    try {
        return run(argc, argv);
    } catch (const std::exception& e) {
        std::fprintf(stderr, "%s\n", e.what());
    } catch (const std::string& error) {
        std::fprintf(stderr, "%s\n", error.c_str());
    } catch (const char* error) {
        std::fprintf(stderr, "%s\n", error);
    }
    return 1;
}
