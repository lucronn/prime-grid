#pragma once

#include "prime_norm_window_reciprocal_scalar.hpp"
#include "prime_norm_window_reciprocal_sixteeninput.hpp"

namespace {

id<MTLLibrary> sharedTransforms(Hardware& hw, NSString *folder, const ScalarProgram& compact,
                               unsigned strip = 0, bool handoff = false) {
    auto read = [&](NSString *name) {
        return readSource([folder stringByAppendingPathComponent:name]);
    };
    // Specialize the same arithmetic and binary passes three times. Keep
    // the kernel entry point outside the per-field namespaces.
    auto scalar = read(@"prime_norm_window_reciprocal_scalar.metal");
    auto slab = read(@"prime_norm_window_reciprocal_slab.metal");
    auto shared = read(@"prime_norm_window_reciprocal_sharedentry.metal");
    auto header = [scalar rangeOfString:@"using namespace metal;"];
    auto entry = [slab rangeOfString:@"kernel void slabEnter"];
    auto kernel = [shared rangeOfString:@"kernel void sharedEnter"];
    require(header.location != NSNotFound && entry.location != NSNotFound && kernel.location != NSNotFound,
            "missing shared transform source boundary");
    auto source = [NSMutableString stringWithString:[scalar substringToIndex:NSMaxRange(header)]];
    for (unsigned i = 0; i < 3; ++i) {
        auto settings = compact.fields.at(i).constants;
        [source appendFormat:@"\nnamespace field%u {\n", i];
        for (NSString *key in @[@"SCALAR_PRIME", @"PRUNE_ALPHA", @"PRUNE_BETA"])
            [source appendFormat:@"#define %@ %@\n", key, settings[key]];
        [source appendString:[scalar substringFromIndex:NSMaxRange(header)]];
        [source appendString:[slab substringToIndex:entry.location]];
        [source appendString:[shared substringToIndex:kernel.location]];
        [source appendString:@"\n#undef SCALAR_PRIME\n#undef PRUNE_ALPHA\n#undef PRUNE_BETA\n}\n"];
    }
    [source appendString:[shared substringFromIndex:kernel.location]];
    NSMutableDictionary *defines = [@{@"SIXTEEN": @1, @"MATCHED_CENTER": @1,
                                      @"PRUNE_PHASE": @1, @"PRUNE_OCTET": @1} mutableCopy];
    if (strip) {
        defines[@"ALIGNED_UNIT"] = @1;
        defines[@"UNIT_STRIP"] = @(strip);
        for (NSString *name in @[@"prime_norm_window_reciprocal_sixteen.metal",
                                 @"prime_norm_window_reciprocal_unitroll.metal",
                                 @"prime_norm_window_reciprocal_unitcolumn.metal"]) {
            [source appendFormat:@"\n%@", read(name)];
        }
        if (handoff)
            [source appendFormat:@"\n%@", read(@"prime_norm_window_reciprocal_handoff.metal")];
    }
    return compile(hw, source, defines);
}

Stage sharedEntry(Hardware& hw, NSString *folder, const ScalarProgram& compact) {
    auto lib = sharedTransforms(hw, folder, compact);
    return pipeline(hw, lib, @"sharedEnter", 512, 512);
}

// Both geometries reuse the same device allocations. A full 18M slab also
// holds the longer signed row. Move the output into the input role only
// after all transforms, the parity reads and the boundary writes finish.
struct WidthPair {
    Hardware& hw;
    ScalarProgram& original;
    ScalarProgram& compact;
    Stage shared;
    Buffer digits, slab, edges, table, status;
    std::array<Buffer, 3> residues;
    static constexpr unsigned groups = (compactM+compactTile-1)/compactTile;
    static constexpr unsigned tableWords = 2*groups*34;

    WidthPair(Hardware& device, ScalarProgram& wide, ScalarProgram& narrow, Stage common = {})
        : hw(device), original(wide), compact(narrow), shared(common),
          digits(storage(hw, 4*scalarSize)), slab(storage(hw, 4*scalarSize)),
          edges(storage(hw, 121*32)), table(storage(hw, tableWords*4)), status(storage(hw, 4)) {
        static_assert(2*production*8 <= scalarSize*4 && (2*compactM+1)*8 <= compactSize*4);
        require(compact.tiles.groups == groups, "bad tile geometry");
        for (auto& buffer : residues) buffer = storage(hw, 4*scalarSize);
    }

    int64_t *row() const { return static_cast<int64_t*>(digits.contents); }

    const char *label(bool candidate) const {
        if (shared.kernel) return candidate ? "16S" : "16";
        return candidate ? "16" : "18";
    }

    double dispatch(bool candidate, unsigned factor, const paired::Input *input, Buffer raw) {
        @autoreleasepool {
            const bool shortWidth = candidate || shared.kernel;
            const auto& plan = shortWidth ? compact : original;
            Args args{shortWidth ? compactM : production, shortWidth ? 9u : 10u,
                      factor, 0, plan.tiles.groups};
            auto failed = static_cast<uint32_t*>(status.contents);
            *failed = 0;
            auto cmd = [hw.queue commandBuffer];
            auto enc = [cmd computeCommandEncoder];
            require(enc != nil, "missing paired encoder");
            auto launch = [&](const Stage& stage) {
                [enc setComputePipelineState:stage.kernel];
                [enc dispatchThreadgroups:MTLSizeMake(stage.groups,1,1)
                     threadsPerThreadgroup:MTLSizeMake(stage.threads,1,1)];
            };
            if (candidate && shared.kernel) {
                [enc setBuffer:digits offset:0 atIndex:0];
                for (unsigned j = 0; j < 3; ++j) {
                    [enc setBuffer:residues[j] offset:0 atIndex:1+j];
                    [enc setBuffer:plan.fields[j].roots offset:0 atIndex:4+j];
                }
                launch(shared);
                // The three slabs are all live. After each inverse the
                // input it consumed becomes the next free output buffer.
                for (unsigned j = 0; j < 3; ++j) {
                    const auto& field = plan.fields[j];
                    [enc setBuffer:residues[j] offset:0 atIndex:1];
                    [enc setBuffer:slab offset:0 atIndex:2];
                    [enc setBuffer:field.roots offset:0 atIndex:3];
                    launch(field.square);
                    launch(field.leave);
                    std::swap(slab, residues[j]);
                }
            } else {
                for (unsigned j = 0; j < 3; ++j)
                    plan.fields[j].encode(enc, digits, slab, residues[j]);
            }
            for (unsigned j = 0; j < 3; ++j) [enc setBuffer:residues[j] offset:0 atIndex:j];
            [enc setBuffer:(shortWidth ? table : digits) offset:0 atIndex:3];
            [enc setBuffer:(raw ? raw : slab) offset:0 atIndex:4];
            [enc setBuffer:status offset:0 atIndex:5];
            [enc setBytes:&args length:sizeof(args) atIndex:6];
            if (raw) {
                // The 18M scalarLift already checks its padding.
                if (shortWidth) launch(plan.padding);
                launch(plan.lift);
            } else {
                require(input != nullptr, "missing multiplier");
                if (shortWidth) {
                    [enc setBytes:input->shortTaps.data() length:sizeof(input->shortTaps) atIndex:7];
                } else {
                    [enc setBytes:input->longTaps.data() length:sizeof(input->longTaps) atIndex:7];
                }
                [enc setBuffer:edges offset:0 atIndex:8];
                launch(plan.padding);
                launch(plan.seams);
                launch(plan.tiles);
            }
            [enc endEncoding];
            [cmd commit];
            [cmd waitUntilCompleted];
            if (cmd.error) throw std::runtime_error(cmd.error.localizedDescription.UTF8String);
            require(cmd.status == MTLCommandBufferStatusCompleted, "paired dispatch incomplete");
            double gpu = 1000*(cmd.GPUEndTime-cmd.GPUStartTime);
            require(gpu > 0 && !*failed, "nonzero padding or missing GPU timestamp");
            if (!raw) std::swap(digits, slab);
            return gpu;
        }
    }

    void checkLifts() {
        Buffer raw = storage(hw, (4*production+1)*sizeof(Word));
        for (bool candidate : {false, true}) {
            const bool shortWidth = candidate || shared.kernel;
            const unsigned n = 2*(shortWidth ? compactM : production);
            for (bool alternating : {false, true}) {
                // The shorter plateau peaks below 24,838 radix-squared
                // units, strictly inside the three-field centered interval.
                const int64_t d = (shortWidth ? 7ll << 33 : 1ll << 35)+(alternating ? -1 : 1);
                auto input = row();
                for (unsigned i = 0; i < n; ++i)
                    input[i] = alternating && (i&1) ? d : -d;
                const int64_t top = shortWidth ? (alternating ? 128 : -129) : 0;
                if (shortWidth) input[n] = top;
                auto result = static_cast<Word*>(raw.contents);
                std::fill_n(result, 2*n+1, Word{0, 0, 0x80000000u});
                double gpu = dispatch(candidate, 1, nullptr, raw);
                for (unsigned k = 0; k <= 2*n; ++k) {
                    unsigned terms = k >= 2*n-1 ? 0 : std::min(k+1, 2*n-1-k);
                    __int128 expected = __int128(d)*d*terms;
                    if (alternating && (k&1)) expected = -expected;
                    if (k >= n && k < 2*n) expected += 2*top*input[k-n];
                    if (k == 2*n) expected = top*top;
                    if (reciprocal::detail::unpack(result[k]) != expected)
                        throw std::runtime_error("paired coefficient mismatch at " + std::to_string(k));
                }
                printf("LIFT %s %u %u %.6f\n", label(candidate), unsigned(alternating), 2*n+1, gpu);
                fflush(stdout);
            }
        }
    }

    void run(unsigned seed, bool checkOnly, bool reverse) {
        @autoreleasepool { checkLifts(); }
        const paired::Input input(seed);
        require(input.table.size() == tableWords && input.longRow.size() == 2*production &&
                input.shortRow.size() == 2*compactM+1, "bad paired input size");
        std::copy(input.table.begin(), input.table.end(), static_cast<uint32_t*>(table.contents));
        constexpr unsigned steps = 2;
        const unsigned factor = checkOnly ? 6 : 1;
        std::array<std::vector<int64_t>, 2> endpoints;
        printf("MEMORY paired %lu\n", hw.device.currentAllocatedSize);

        // Check each two-step chain independently against GMP before
        // timing it. An entire trial includes two driver round trips.
        for (int trial = -1; trial < (checkOnly ? 0 : 8); ++trial) {
            for (int slot = 0; slot < 2; ++slot) {
                const bool candidate = bool(slot) ^ reverse ^ (trial >= 0 && (trial&1));
                const bool shortWidth = candidate || shared.kernel;
                const auto& start = shortWidth ? input.shortRow : input.longRow;
                std::copy(start.begin(), start.end(), row());
                double gpu = 0;
                auto began = Clock::now();
                for (unsigned i = 0; i < steps; ++i)
                    gpu += dispatch(candidate, factor, &input, nil);
                const double wall = elapsed(began);
                const auto width = label(candidate);
                auto& expected = endpoints[shared.kernel ? 0 : candidate];
                if (trial < 0) {
                    auto verify = Clock::now();
                    input.check(row(), shortWidth, factor, steps);
                    printf("ORACLE %s %u %u %.6f %.6f\n", width, factor, steps, gpu, elapsed(verify));
                    if (!expected.empty())
                        require(std::equal(expected.begin(), expected.end(), row()), "shared entry changed digits");
                    else if (shared.kernel || !checkOnly)
                        expected.assign(row(), row()+start.size());
                } else {
                    require(std::equal(expected.begin(), expected.end(), row()),
                            "paired output disagrees with checked endpoint");
                    printf("WIDTH %d %s %u %.6f %.6f\n", trial, width, steps, gpu, wall);
                }
                fflush(stdout);
            }
            if (trial >= 0) std::this_thread::sleep_for(240ms);
        }
    }
};

void compareEntries(NSString *folder, unsigned seed, bool checkOnly, bool reverse, bool compileOnly) {
    Hardware hw(1);
    ScalarProgram compact(hw, folder, "sixteen");
    auto stage = sharedEntry(hw, folder, compact);
    printf("SETUP stream 16 shared=%lu/%lu\n", compact.seams.kernel.staticThreadgroupMemoryLength,
           compact.tiles.kernel.staticThreadgroupMemoryLength);
    printf("SETUP shared 16S shared=%lu\n", stage.kernel.staticThreadgroupMemoryLength);
    if (compileOnly) return;
    WidthPair pair(hw, compact, compact, stage);
    pair.run(seed, checkOnly, reverse);
}

void compareWidths(NSString *folder, unsigned seed, bool checkOnly, bool reverse, bool compileOnly) {
    Hardware hw(1);
    ScalarProgram original(hw, folder, "matched");
    ScalarProgram compact(hw, folder, "sixteen");
    for (const auto *plan : {&original, &compact}) {
        printf("SETUP stream %u shared=%lu/%lu\n", plan == &compact ? 16 : 18,
               plan->seams.kernel.staticThreadgroupMemoryLength, plan->tiles.kernel.staticThreadgroupMemoryLength);
    }
    if (compileOnly) return;
    WidthPair pair(hw, original, compact);
    pair.run(seed, checkOnly, reverse);
}
} // namespace
