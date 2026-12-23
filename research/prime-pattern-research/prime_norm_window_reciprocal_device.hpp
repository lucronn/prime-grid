#pragma once

#include "mersenne_radix_plan.hpp"
#include "prime_norm_window_reciprocal_oracle.hpp"
#include "prime_norm_window_reciprocal_inputs.hpp"

namespace {

using reciprocal::Word;
constexpr unsigned production = 4613789;
constexpr unsigned tile = 253;
struct Args { unsigned m, count, factor, bits, groups; };

Buffer storage(Hardware& hw, unsigned bytes) {
    return allocate(hw.device, (bytes+7)/8);
}

void checkScores(const uint32_t *bins, unsigned groups, const uint64_t *scores) {
    std::array<uint64_t, 256> totals{};
    totals.back() = 1;
    for (unsigned i = 0; i < groups; ++i)
        for (unsigned j = 0; j < 256; ++j) totals[j] += bins[i*256+j];
    std::array<uint64_t, 6> expected{};
    for (unsigned j = 0; j < 256; ++j) {
        unsigned left = 256+j, right = 257+j;
        auto next = [](unsigned x) { return std::min(2*x, 1024-2*x); };
        for (auto& s : expected) {
            unsigned peak = std::max(left, right);
            s += totals[j]*peak*peak;
            left = next(left);
            right = next(right);
        }
    }
    require(std::equal(expected.begin(), expected.end(), scores), "shift scores disagree");
    auto best = std::min_element(expected.begin(), expected.end());
    require(scores[6] == unsigned(best-expected.begin()), "wrong shift selected");
}

struct Trial {
    Hardware& hw;
    unsigned m, groups;
    Buffer raw, edge, work, digits, hist, partial, scores;
    Stage boundaries, materialize, finish, fused, reduce, choose;
    std::array<uint64_t, 58> taps{};

    Trial(Hardware& device, id<MTLLibrary> lib, unsigned length, bool fixedShift = false,
          unsigned digitBufferBytes = 0)
        : hw(device), m(length), groups((m+tile-1)/tile),
          raw(storage(hw, (4*m+1)*sizeof(Word))), edge(storage(hw, 121*32)),
          work(fixedShift || hw.first.length >= 2*m*sizeof(Word) ? hw.first : storage(hw, 2*m*sizeof(Word))),
          digits(storage(hw, std::max(2*m*8, digitBufferBytes))),
          hist(fixedShift ? nil : storage(hw, groups*256*4)),
          partial(fixedShift ? nil : storage(hw, ((groups+63)/64)*256*4)),
          scores(storage(hw, 7*8)),
          boundaries(pipeline(hw, lib, @"boundaries", 1, 128)),
          materialize(pipeline(hw, lib, @"materialize", (m+255)/256, 256)),
          finish(pipeline(hw, lib, @"finishTiles", groups, 256)),
          fused(pipeline(hw, lib, @"fusedTiles", groups, 256)),
          reduce(pipeline(hw, lib, @"partialCounts", (groups+63)/64, 256)),
          choose(pipeline(hw, lib, @"chooseShift", 1, 256)) {}

    void encode(id<MTLComputeCommandEncoder> enc, bool local, Args args) const {
        [enc setBuffer:raw offset:0 atIndex:0];
        [enc setBytes:&args length:sizeof(args) atIndex:1];
        [enc setBytes:taps.data() length:args.count*sizeof(uint64_t) atIndex:2];
        [enc setBuffer:edge offset:0 atIndex:3];
        [enc setBuffer:work offset:0 atIndex:4];
        [enc setBuffer:digits offset:0 atIndex:5];
        [enc setBuffer:hist offset:0 atIndex:6];
        [enc setBuffer:partial offset:0 atIndex:7];
        [enc setBuffer:scores offset:0 atIndex:8];
        auto run = [&](const Stage& task) {
            [enc setComputePipelineState:task.kernel];
            [enc dispatchThreadgroups:MTLSizeMake(task.groups, 1, 1)
                threadsPerThreadgroup:MTLSizeMake(task.threads, 1, 1)];
        };
        run(boundaries);
        if (local) run(fused);
        else {
            run(materialize);
            run(finish);
        }
        if (hist) {
            run(reduce);
            run(choose);
        }
    }

    double dispatch(bool local, Args args) const {
        @autoreleasepool {
            auto cmd = [hw.queue commandBuffer];
            auto enc = [cmd computeCommandEncoder];
            require(enc != nil, "encoder unavailable");
            encode(enc, local, args);
            [enc endEncoding];
            [cmd commit];
            [cmd waitUntilCompleted];
            if (cmd.error) throw std::runtime_error(cmd.error.localizedDescription.UTF8String);
            require(cmd.status == MTLCommandBufferStatusCompleted, "incomplete dispatch");
            double ms = 1000*(cmd.GPUEndTime - cmd.GPUStartTime);
            require(ms > 0, "missing GPU timestamp");
            return ms;
        }
    }

    void check(unsigned count, unsigned factor, unsigned shift) const {
        auto bins = static_cast<const uint32_t*>(hist.contents);
        auto answer = static_cast<const uint64_t*>(scores.contents);
        reciprocal::check(static_cast<const Word*>(raw.contents), m, taps.data(), count, factor,
                          shift, static_cast<const int64_t*>(digits.contents), bins, tile);
        checkScores(bins, groups, answer);
    }

    void verify(unsigned seed, unsigned count, unsigned factor, unsigned shift) {
        reciprocal::fillTaps(taps.data(), count, seed);
        for (bool local : {false, true}) {
            std::fill_n(static_cast<int64_t*>(digits.contents), 2*m, INT64_MAX);
            std::fill_n(static_cast<uint32_t*>(hist.contents), groups*256, UINT32_MAX);
            std::fill_n(static_cast<uint32_t*>(partial.contents), ((groups+63)/64)*256, UINT32_MAX);
            std::fill_n(static_cast<uint64_t*>(scores.contents), 7, UINT64_MAX);
            double ms = dispatch(local, {m, count, factor, 2*shift, groups});
            auto start = Clock::now();
            check(count, factor, shift);
            auto answer = static_cast<const uint64_t*>(scores.contents);
            printf("PASS %u %u %u %u %u %llu %.6f %.6f\n", m, count, factor, shift,
                   unsigned(local), (unsigned long long)answer[6], ms, elapsed(start));
        }
    }

    void time(unsigned seed, unsigned orderMask) {
        std::array<std::array<uint64_t, 58>, 2> inputs{};
        constexpr unsigned lengths[] = {58, 10};
        for (unsigned w = 0; w < 2; ++w) reciprocal::fillTaps(inputs[w].data(), lengths[w], seed);
        for (int r = -2; r < 8; ++r) {
            unsigned order = unsigned(r+2) ^ orderMask;
            for (unsigned j = 0; j < 2; ++j) {
                unsigned w = j ^ (order & 1);
                taps = inputs[w];
                for (unsigned k = 0; k < 2; ++k) {
                    unsigned local = k ^ ((order >> 1) & 1) ^ j;
                    auto start = Clock::now();
                    double gpu = dispatch(local, {m, lengths[w], 1, 0, groups});
                    printf("%s %d %u %u %.6f %.6f\n", r < 0 ? "WARM" : "TIME",
                           r, lengths[w], local, gpu, elapsed(start));
                    if (r == 7 && j == 1 && k == 1) {
                        check(lengths[w], 1, 0);
                        printf("ENDPOINT %u %u\n", lengths[w], local);
                    }
                }
            }
            std::this_thread::sleep_for(140ms);
        }
    }
};
} // namespace
