// Isolated M61 stage benchmark. All input entries are arbitrary field
// elements, so no assumptions about a particular exponent or carry are needed.
#include "Args.h"
#include "Gpu.h"
#include "TrigBufCache.h"

#include <array>
#include <bit>
#include <chrono>
#include <cstdio>
#include <random>
#include <stdexcept>
#include <thread>

namespace {
constexpr unsigned width = 2048, height = 512, rows = 5;
constexpr unsigned complexCount = width*height*rows;
constexpr u64 prime = (u64(1) << 61) - 1;
constexpr unsigned repeats = 6;
using Clock = std::chrono::steady_clock;
using Data = std::vector<double>;

// Physical row r, binary height y and width frequency x. Compare outputs
// in the original layout used by readCarryFusedLine for the three-pass plan.
unsigned nativeOut(unsigned x, unsigned y, unsigned r) {
    return y/16*16*width*rows + x/8*128*rows + r*128 + y%16*8 + x%8;
}

unsigned compact(unsigned x, unsigned y, unsigned r) {
    const unsigned j = (r + 3*(y & ~1u)) % 5;
    return (j*height + y/32*32)*width + 32*x + y%32;
}

Data inputs(unsigned seed, bool packed) {
    Data raw(2*complexCount);
    std::mt19937_64 gen(seed);
    for (unsigned r = 0; r < rows; ++r) {
        for (unsigned y = 0; y < height; ++y) {
            for (unsigned x = 0; x < width; ++x) {
                unsigned pos = packed ? compact(x,y,r) : (r*height+y)*width+x;
                for (unsigned part : {0u, 1u}) {
                    u64 value = gen() % prime;
                    if (seed == 0) value = (x + 3*y + r + part) % 7 ? 0 : prime-1;
                    raw[2*pos+part] = std::bit_cast<double>(value);
                }
            }
        }
    }
    return raw;
}

void compare(const Data& ref, const Data& seen, bool packed) {
    unsigned nonzero = 0;
    for (unsigned r = 0; r < rows; ++r) {
        for (unsigned y = 0; y < height; ++y) {
            for (unsigned x = 0; x < width; ++x) {
                unsigned expected = nativeOut(x,y,r);
                unsigned pos = packed ? compact(x,y,r) : expected;
                for (unsigned part : {0u, 1u}) {
                    auto a = std::bit_cast<u64>(ref[2*expected+part]);
                    auto b = std::bit_cast<u64>(seen[2*pos+part]);
                    if (a != b) {
                        std::fprintf(stderr, "DIFF packed=%d x=%u y=%u row=%u part=%u %llx %llx\n",
                                     int(packed), x, y, r, part, (unsigned long long)a, (unsigned long long)b);
                        throw std::runtime_error("orbit output differs");
                    }
                    nonzero += a % prime != 0;
                }
            }
        }
    }
    if (!nonzero) throw std::runtime_error("empty reference");
}
}

struct CheckedBlock {
    static void test(Gpu& gpu, bool timed) {
        if (!gpu.tail_single_wide || !gpu.tail_single_kernel || gpu.in_place || gpu.multi_q ||
            gpu.N != 2*complexCount || gpu.nH != 8 || gpu.nW != 8 || gpu.msplit)
            throw std::runtime_error("unexpected control plan");
        Kernel orbit("orbitSquareGF61", &gpu.compiler, gpu.profile.make("orbitSquareGF61"),
                     &gpu.queue, "tailsquare.cl", "orbitSquareGF61", complexCount/16,
                     gpu.kernelDefines(Gpu::K61) + " -DORBIT_TEST=1 ");
        orbit.setFixedArgs(3, gpu.bufTrigH, gpu.bufTrigM);
        Buffer<double> plain(nullptr, &gpu.queue, 2*complexCount);
        Buffer<double> packed(nullptr, &gpu.queue, 2*complexCount);
        auto run = [&](unsigned mode) {
            if (mode == 0) {
                gpu.kfftMidInGF61(gpu.buf1, plain, 0u);
                gpu.ktailSquareGF61(gpu.buf3, gpu.buf1, 0u);
                gpu.kfftMidOutGF61(gpu.buf1, gpu.buf3, 0u);
            } else {
                orbit(gpu.buf1, mode == 1 ? plain : packed, mode == 1 ? 0u : 3u);
            }
        };
        for (unsigned seed : {0u, 20261220u}) {
            plain.write(inputs(seed, false));
            packed.write(inputs(seed, true));
            gpu.queue.finish();
            run(0);
            auto ref = gpu.buf1.read(2*complexCount);
            for (unsigned mode : {1u, 2u}) {
                gpu.buf1.zero();
                run(mode);
                compare(ref, gpu.buf1.read(2*complexCount), mode == 2);
                std::printf("MATCH %u %u %u\n", seed, mode, complexCount);
            }
        }
        if (!timed) return;
        constexpr unsigned order[][3] = {
            {0,1,2}, {1,2,0}, {2,0,1}, {2,1,0}, {0,2,1}, {1,0,2}
        };
        for (unsigned round = 0; round < std::size(order); ++round) {
            for (unsigned mode : order[round]) {
                run(mode);
                gpu.queue.finish();
                auto start = Clock::now();
                for (unsigned i = 0; i < repeats; ++i) run(mode);
                gpu.queue.finish();
                double ms = std::chrono::duration<double, std::milli>(Clock::now()-start).count();
                std::printf("STAGE %u %u %u %.6f\n", round, mode, repeats, ms/repeats);
                std::this_thread::sleep_for(std::chrono::milliseconds(180));
            }
        }
        plain.write(inputs(1048583u, false));
        packed.write(inputs(1048583u, true));
        gpu.queue.finish();
        run(0);
        auto ref = gpu.buf1.read(2*complexCount);
        for (unsigned mode : {1u, 2u}) {
            gpu.buf1.zero();
            run(mode);
            compare(ref, gpu.buf1.read(2*complexCount), mode == 2);
            std::printf("MATCH 1048583 %u %u\n", mode, complexCount);
        }
    }
};

int main(int argc, char** argv) {
    std::setvbuf(stdout, nullptr, _IONBF, 0);
    try {
        Args args;
        args.proofResultDir = args.proofToVerifyDir = args.cacheDir = ".";
        args.setDefaults();
        Context context(getDevice(args.device));
        Background background;
        TrigBufCache cache(&context);
        GpuCommon shared{&context, &args, &cache, &background};
        FFTConfig plan{"3:2K:5:512:101"};
        if (!plan.isPfa() || plan.shape.fft_type != FFT61 || plan.size() != 2*complexCount)
            throw std::runtime_error("expected 10M with five M61 rows");
        std::vector<KeyVal> flags{{"TAIL_KERNELS","0"}, {"TAIL_TRIGS61","0"}, {"INPLACE","0"},
                                  {"MULTI_Q","0"}, {"PAD","0"}, {"OUT_WG","128"}, {"OUT_SIZEX","16"}};
        auto gpu = Gpu::make(150000001, shared, plan, flags);
        CheckedBlock::test(*gpu, argc == 2 && std::string_view(argv[1]) == "time");
        return 0;
    } catch (const std::exception& e) {
        std::fprintf(stderr, "%s\n", e.what());
    } catch (const std::string& e) {
        std::fprintf(stderr, "%s\n", e.c_str());
    } catch (const char* e) {
        std::fprintf(stderr, "%s\n", e);
    }
    return 1;
}
