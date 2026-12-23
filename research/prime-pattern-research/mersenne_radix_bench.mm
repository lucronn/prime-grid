#include "mersenne_radix_plan.hpp"

namespace {
struct Probe : Plan {
    using Plan::Plan;

    double dispatch(Hardware& hw, unsigned firstStage, unsigned endStage) const {
        @autoreleasepool {
            auto cmd = [hw.queue commandBuffer];
            auto enc = [cmd computeCommandEncoder];
            require(enc != nil, "encoder unavailable");
            encode(hw, enc, hw.first, firstStage, endStage);
            [enc endEncoding];
            [cmd commit];
            [cmd waitUntilCompleted];
            if (cmd.error) throw std::runtime_error(cmd.error.localizedDescription.UTF8String);
            require(cmd.status == MTLCommandBufferStatusCompleted, "incomplete dispatch");
            double gpuMs = 1000*(cmd.GPUEndTime - cmd.GPUStartTime);
            require(gpuMs > 0, "missing GPU timestamp");
            return gpuMs;
        }
    }

    void prepare(const std::vector<Pair>& reference) const {
        auto begin = Clock::now();
        auto *source = static_cast<Pair*>(input.contents);
        for (unsigned row = 0; row < radix; ++row) {
            for (unsigned j = 0; j < length; ++j)
                source[address(row, j)] = reference[row*length + j];
        }
        printf("PACK %u %u %.2f\n", radix, width, elapsed(begin));
    }

    void check(Hardware& hw, const std::vector<Pair>& expected, const char *name) const {
        double gpuMs = dispatch(hw, 0, 5);
        auto begin = Clock::now();
        auto *output = static_cast<Pair*>(hw.first.contents);
        for (unsigned row = 0; row < radix; ++row) {
            for (unsigned j = 0; j < length; ++j) {
                Pair got = output[address(row,j)], want = expected[row*length + j];
                if (got != want) {
                    fprintf(stderr, "radix=%u width=%u case=%s row=%u j=%u got=(%u,%u) expected=(%u,%u)\n",
                            radix, width, name, row, j, got.a, got.b, want.a, want.b);
                    throw std::runtime_error("GPU mismatch");
                }
            }
        }
        printf("PASS %u %u %s components=%u gpu_ms=%.3f compare_ms=%.2f\n",
               radix, width, name, 2*count, gpuMs, elapsed(begin));
    }
};

void benchmark(NSString *directory, std::string_view mode) {
    bool replicate = mode == "--replicate";
    bool paired = replicate || mode == "--paired";
    unsigned seed = replicate ? 409909919u : 332268407u;
    Hardware hw;
    printf("DEVICE %s seed=%u\n", hw.device.name.UTF8String, seed);
    NSString *source = transformSource(directory, 31);
    std::array<Probe,4> plans = {Probe(hw,source,5,512), Probe(hw,source,11,512),
                                Probe(hw,source,5,1024), Probe(hw,source,11,1024)};
    for (unsigned index : {0u,1u}) {
        const auto& plan = plans[index];
        const auto& wide = plans[index+2];
        const unsigned radix = plan.radix, length = plan.length;
        auto begin = Clock::now();
        std::vector<Pair> data(plan.count);
        for (unsigned j = 0; j < length; ++j)
            data[(radix-1)*length + j] = (j & 1) ? Pair{1,12} : Pair{5,prime-2};
        printf("INPUT %u self_ms=%.3f\n", radix, elapsed(begin));
        plan.prepare(data);
        wide.prepare(data);
        // Only binary frequencies 0 and L/2 have support. Even and odd
        // digits start in row R-1. Odd times odd advances by one pair.
        auto residue = [&](int x) { return uint32_t((int64_t(x)*length + prime) % prime); };
        for (unsigned j = 0; j < length; ++j) {
            int sign = (j & 1) ? -1 : 1;
            data[(radix-2)*length+j] = {residue(9+4*sign), residue(30-28*sign)};
            data[(radix-1)*length+j] = {residue(25-49*sign),0};
        }
        plan.check(hw, data, "self");
        wide.check(hw, data, "self");
        begin = Clock::now();
        std::mt19937 rng(seed);
        auto digit = [&]() { return uint32_t(rng() % prime); };
        for (unsigned i = 0; i < plan.count; ++i)
            data[(i % plan.radix)*plan.length + i % plan.length] = {digit(), digit()};
        printf("INPUT %u dense_ms=%.3f\n", radix, elapsed(begin));
        plan.prepare(data);
        wide.prepare(data);
        begin = Clock::now();
        oracle::square(data, radix, length, plan.narrowRoot());
        printf("ORACLE %u %.2f\n", radix, elapsed(begin));
        plan.check(hw, data, "dense");
        wide.check(hw, data, "dense");
        std::this_thread::sleep_for(100ms);
    }

    // Four orders balance position and nearest-neighbour effects. The two
    // widths use identical data at each size. Each timed square restarts
    // from the immutable dense input validated above.
    constexpr unsigned orders[4][4] = {{0,1,3,2}, {1,2,0,3}, {2,3,1,0}, {3,0,2,1}};
    unsigned timedTrials = paired ? 24 : 8;
    for (unsigned trial = 0; trial < 2 + timedTrials + 4; ++trial) {
        for (unsigned position = 0; position < 4; ++position) {
            unsigned i = orders[trial % 4][position];
            if (paired && trial >= 2 && trial < 2 + timedTrials) {
                // Compare each ordered block with its immediate time reversal.
                unsigned block = (trial-2)/2;
                unsigned order = replicate ? 3-block%4 : block%4;
                bool reverse = (trial % 2 != 0) != replicate;
                i = orders[order][reverse ? 3-position : position];
            }
            const auto& plan = plans[i];
            if (trial < 2 + timedTrials) {
                auto start = Clock::now();
                double gpu = plan.dispatch(hw, 0, 5);
                double wall = elapsed(start);
                printf("%s %u %u %u %.6f %.6f\n", trial < 2 ? "WARM" : "TIME",
                       trial, plan.radix, plan.width, gpu, wall);
            } else {
                printf("PROFILE %u %u %u", trial, plan.radix, plan.width);
                for (unsigned phase = 0; phase < 5; ++phase)
                    printf(" %.6f", plan.dispatch(hw, phase, phase+1));
                printf("\n");
            }
            if (!paired) std::this_thread::sleep_for(100ms);
        }
        if (paired && (trial % 2 || trial >= 2 + timedTrials))
            std::this_thread::sleep_for(400ms);
    }
    printf("ALLOCATED %lu\n", hw.device.currentAllocatedSize);
}
} // namespace

int main(int argc, char **argv) {
    @autoreleasepool {
        try {
            std::string_view mode = argc == 3 ? argv[2] : "";
            require(argc == 2 || mode == "--paired" || mode == "--replicate",
                    "pass the Metal directory and optionally --paired or --replicate");
            benchmark([NSString stringWithUTF8String:argv[1]], mode);
        } catch (const std::exception& error) {
            fprintf(stderr, "%s\n", error.what());
            return 1;
        }
    }
    return 0;
}
