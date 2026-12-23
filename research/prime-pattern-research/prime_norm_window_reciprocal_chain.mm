#include "prime_norm_window_reciprocal_device.hpp"
#include "prime_norm_window_reciprocal_verify.hpp"
#include "prime_norm_window_reciprocal_scalar.hpp"
#include "prime_norm_window_reciprocal_sixteenbench.hpp"
#include "prime_norm_window_reciprocal_unitbench.hpp"

namespace {

using Row = std::vector<int64_t>;

id<MTLLibrary> reductionLibrary(Hardware& hw, NSString *folder, unsigned side) {
    auto source = [&](NSString *name) {
        return readSource([folder stringByAppendingPathComponent:name]);
    };
    auto code = [NSString stringWithFormat:@"%@\n%@", source(@"prime_norm_window_reciprocal_metal.metal"),
                 source(@"prime_norm_window_reciprocal_chain.metal")];
    return compile(hw, code, @{@"SIDE": @(side)});
}

struct Chain {
    Hardware hw;
    id<MTLLibrary> lib;
    Trial fold;
    Plan narrow, wide;
    Stage pack, recover;
    Buffer failed;

    Chain(NSString *folder, unsigned side, unsigned m)
        : hw(18*side*side), lib(reductionLibrary(hw, folder, side)), fold(hw, lib, m),
          narrow(hw, transformSource(folder, 31), 9, side, 31, nil, side*side),
          wide(hw, transformSource(folder, 61), 9, side, 61, nil, side*side),
          pack(pipeline(hw, lib, @"packSquare", narrow.count/256, 256)),
          recover(pipeline(hw, lib, @"recoverSquare", narrow.count/256, 256)),
          failed(storage(hw, sizeof(uint32_t))) {
        require(2*narrow.count >= 4*m+1 && narrow.count%256 == 0, "short transform");
        printf("MEMORY %u %lu\n", m, hw.device.currentAllocatedSize);
    }

    double square(unsigned count, unsigned factor, unsigned& shift, bool stream = false) {
        @autoreleasepool {
            require(!stream, "streaming requires scalar residues");
            Args args{fold.m, count, factor, 2*shift, fold.groups};
            auto error = static_cast<uint32_t*>(failed.contents);
            *error = 0;
            auto cmd = [hw.queue commandBuffer];
            auto enc = [cmd computeCommandEncoder];
            require(enc != nil, "missing encoder");
            auto convert = [&](const Stage& s) {
                [enc setComputePipelineState:s.kernel];
                [enc setBuffer:fold.digits offset:0 atIndex:0];
                [enc setBytes:&args length:sizeof(args) atIndex:1];
                [enc setBuffer:narrow.input offset:0 atIndex:2];
                [enc setBuffer:wide.input offset:0 atIndex:3];
                [enc setBuffer:fold.raw offset:0 atIndex:4];
                [enc setBuffer:failed offset:0 atIndex:5];
                [enc dispatchThreadgroups:MTLSizeMake(s.groups,1,1)
                     threadsPerThreadgroup:MTLSizeMake(s.threads,1,1)];
            };
            convert(pack);
            narrow.encode(hw, enc, narrow.input);
            wide.encode(hw, enc, wide.input);
            convert(recover);
            fold.encode(enc, true, args);
            [enc endEncoding];
            [cmd commit];
            [cmd waitUntilCompleted];
            if (cmd.error) throw std::runtime_error(cmd.error.localizedDescription.UTF8String);
            require(cmd.status == MTLCommandBufferStatusCompleted, "incomplete square");
            double gpu = 1000*(cmd.GPUEndTime-cmd.GPUStartTime);
            require(gpu > 0 && !*error, "nonzero padding or missing timestamp");
            const auto *scores = static_cast<const uint64_t*>(fold.scores.contents);
            require(scores[6] < 6, "bad next shift");
            shift = unsigned(scores[6]);
            __int128 bound = (__int128(scores[shift]) << 52)
                + __int128(2*fold.m+1)*((1ll << 40)+256);
            require(bound < reciprocal::input_detail::fieldProduct, "unsafe next energy");
            return gpu;
        }
    }
};

void prepare(Trial& fold, const Row& input, unsigned seed, unsigned count) {
    require(input.size() == 2*fold.m, "invalid input size");
    std::copy(input.begin(), input.end(), static_cast<int64_t*>(fold.digits.contents));
    reciprocal::fillTaps(fold.taps.data(), count, seed);
    if (count == 10) {
        // Choose u in [2^359, 5*2^357), hence x=(u-3)/6 is a valid
        // initial offset for the bounded ten-digit progression.
        uint64_t delta = (fold.taps[9] >> 33)-4;
        fold.taps[9] -= delta << 33;
        fold.taps[0] += (delta*2) % 6;
        if (fold.taps[0] >= (1ull << 36)) fold.taps[0] -= 6;
    }
    uint64_t remainder = fold.taps[0];
    for (unsigned j = 1; j < count; ++j) remainder += 4*fold.taps[j];
    require(remainder % 6 == 3, "invalid reciprocal line");
}

template<class Test>
void reference(Test& test, const Row& input, unsigned seed, unsigned count, unsigned factor,
               unsigned shift, unsigned steps) {
    auto& fold = test.fold;
    prepare(fold, input, seed, count);
    unsigned start = shift;
    double gpu = 0;
    for (unsigned step = 0; step < steps; ++step) {
        unsigned s = shift;
        gpu += test.square(count, factor, shift);
        if (fold.m < production) fold.check(count, factor, s);
    }
    if (fold.hist) checkScores(static_cast<const uint32_t*>(fold.hist.contents), fold.groups,
                static_cast<const uint64_t*>(fold.scores.contents));
    auto begin = Clock::now();
    reciprocal::checkChain(input.data(), static_cast<const int64_t*>(fold.digits.contents),
                           fold.m, fold.taps.data(), count, factor, steps);
    printf("GMP %u %u %u %u %u %u %.6f %.6f\n", fold.m, count, factor, start,
           steps, shift, gpu, elapsed(begin));
    fflush(stdout);
}

Row startingRow(unsigned m, unsigned seed) {
    std::mt19937_64 rng(seed);
    Row input(2*m);
    __int128 energy = 0;
    for (auto& d : input) {
        d = int64_t(rng() & ((1ull << 36)-1)) - (1ll << 35);
        energy += __int128(d)*d;
    }
    require(energy < reciprocal::input_detail::fieldProduct, "unsafe unshifted input");
    return input;
}

void smallChecks(NSString *folder, unsigned seed) {
    Chain test(folder, 32, 4501);
    auto input = startingRow(test.fold.m, seed);
    input.front() = -(1ll << 35)-1;
    input.back() = 1ll << 35;
    for (unsigned shift = 0; shift < 6; ++shift) {
        unsigned factor = std::array{1u, 3u, 6u}[shift%3];
        for (unsigned taps : {10u, 58u})
            reference(test, input, seed+shift, taps, factor, shift, 3);
    }
}

template<class Test>
void fullChecks(Test& test, unsigned seed, bool repeat, bool paired = false) {
    auto digits = [&] { return static_cast<const int64_t*>(test.fold.digits.contents); };
    auto input = startingRow(production, seed);
    std::array<Row, 2> expected;
    constexpr unsigned widths[] = {58, 10};
    constexpr unsigned steps = 2;
    for (unsigned j = 0; j < 2; ++j) {
        reference(test, input, seed, widths[j], 1, 0, steps);
        expected[j].assign(digits(), digits()+input.size());
    }
    // Each of four plans leads once, each ordered adjacency occurs
    // once per block. The replicate reverses every launch sequence.
    constexpr unsigned rotation[] = {0, 1, 3, 2};
    unsigned plans = paired ? 4 : 2;
    for (unsigned r = 0; r < 8; ++r) {
        for (unsigned j = 0; j < plans; ++j) {
            unsigned slot = repeat ? plans-1-j : j;
            unsigned plan = (r+rotation[slot]) % plans;
            bool alternative = plan >= 2;
            unsigned index = plan % 2;
            unsigned count = widths[index], shift = 0;
            prepare(test.fold, input, seed, count);
            double gpu = 0;
            auto begin = Clock::now();
            for (unsigned i = 0; i < steps; ++i) gpu += test.square(count, 1, shift, alternative);
            double wall = elapsed(begin);
            require(std::equal(expected[index].begin(), expected[index].end(), digits()),
                    "timed chain disagrees with the GMP-checked endpoint");
            printf("%s %u %u %u %u %.6f %.6f\n", alternative ? "FLOW" : "CHAIN",
                   r, count, steps, shift, gpu, wall);
            fflush(stdout);
        }
        std::this_thread::sleep_for(240ms);
    }
}
} // namespace

int main(int argc, char **argv) {
    @autoreleasepool {
        try {
            require(argc >= 2, "expected source folder");
            bool repeat = false, small = false, scalar = false, stream = false;
            bool sixteen = false, shared = false, aligned = false, handoff = false, compileOnly = false;
            std::string_view prune;
            for (int i = 2; i < argc; ++i) {
                std::string_view mode = argv[i];
                if (mode == "--replicate") repeat = true;
                else if (mode == "--check") small = true;
                else if (mode == "--scalar") scalar = true;
                else if (mode == "--stream") stream = true;
                else if (mode == "--sixteen") sixteen = true;
                else if (mode == "--shared") shared = true;
                else if (mode == "--aligned") aligned = true;
                else if (mode == "--handoff") handoff = true;
                else if (mode == "--compile-only") compileOnly = true;
                else if (mode == "--prune" && i+1 < argc) {
                    prune = argv[++i];
                    require(prune == "phase" || prune == "octet", "invalid transform mode");
                }
                else throw std::runtime_error("invalid mode");
            }
            require(unsigned(scalar)+unsigned(stream)+unsigned(sixteen)+unsigned(shared)
                    +unsigned(aligned)+unsigned(handoff)+unsigned(!prune.empty()) <= 1,
                    "choose a single arithmetic comparison");
            require(!compileOnly || ((sixteen || shared || aligned || handoff) && !small && !repeat),
                    "compile-only requires --sixteen, --shared, --aligned or --handoff alone");
            auto folder = [NSString stringWithUTF8String:argv[1]];
            unsigned seed = repeat ? 207800361u : 360002079u;
            printf("CHAIN_SEED %u\n", seed);
            if (aligned || handoff) {
                compareAligned(folder, seed, small, repeat, compileOnly, handoff);
                return 0;
            }
            if (shared) {
                compareEntries(folder, seed, small, repeat, compileOnly);
                return 0;
            }
            if (sixteen) {
                compareWidths(folder, seed, small, repeat, compileOnly);
                return 0;
            }
            bool paired = stream || !prune.empty();
            if (scalar || paired) {
                if (!prune.empty()) printf("PRUNE %s\n", prune.data());
                ScalarChain test(folder, prune);
                test.checkRaw(paired);
                if (!small) fullChecks(test, seed, repeat, paired);
            } else {
                @autoreleasepool { smallChecks(folder, seed); }
                if (!small) {
                    Chain test(folder, 1024, production);
                    fullChecks(test, seed, repeat);
                }
            }
        } catch (const std::exception& error) {
            fprintf(stderr, "%s\n", error.what());
            return 1;
        }
    }
    return 0;
}
