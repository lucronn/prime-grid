#pragma once
#include "prime_norm_window_reciprocal_device.hpp"

namespace {
constexpr unsigned scalarSize = 18u << 20;
constexpr unsigned compactSize = 16u << 20;
constexpr unsigned compactM = 4152410;
constexpr unsigned unitM = 1014*4096;
constexpr unsigned compactTile = 256;
static_assert(compactM*40+4 == production*36);

struct ScalarField {
    Stage enter, square, leave;
    Buffer roots;
    NSDictionary *constants;

    ScalarField(Hardware& hw, NSString *source, uint32_t p, uint32_t omega, std::string_view prune)
        : roots(storage(hw, (prune == "sixteen" || prune == "aligned" ? 8192 : 12800)*4)) {
        const bool aligned = prune == "aligned";
        const bool compact = prune == "sixteen" || aligned;
        const bool matched = compact || prune == "matched";
        const unsigned length = compact ? compactSize : scalarSize;
        const unsigned height = length/4096;
        auto power = [p, omega](unsigned exponent) {
            uint64_t result = 1, x = omega;
            while (exponent) {
                if (exponent & 1) result = result*x % p;
                x = x*x % p;
                exponent >>= 1;
            }
            return result;
        };
        require(power(length) == 1 && power(length/2) != 1 && (compact || power(length/3) != 1),
                "incorrect scalar root order");
        auto table = static_cast<uint32_t*>(roots.contents);
        auto fill = [&](unsigned offset, unsigned count, unsigned step) {
            uint64_t x = (1ull << 32) % p;
            uint64_t z = power(step);
            for (unsigned j = 0; j < count; ++j) {
                table[offset+j] = uint32_t(x);
                x = x*z % p;
            }
        };
        fill(0, 4096, height);
        if (!compact) fill(4096, height, 4096);
        fill(compact ? 4096 : 8704, 4096, 1);
        auto defines = [NSMutableDictionary dictionary];
        defines[@"SCALAR_PRIME"] = [NSString stringWithFormat:@"%uu", p];
        if (!prune.empty()) defines[@"PRUNE_PHASE"] = @1;
        if (matched) defines[@"MATCHED_CENTER"] = @1;
        if (compact) defines[@"SIXTEEN"] = @1;
        if (aligned) defines[@"ALIGNED_UNIT"] = @1;
        if (prune == "octet" || matched) {
            // Both powers are already in Montgomery form.
            auto half = [p](uint64_t value) {
                value %= p;
                return uint32_t((value+(value%2)*p)/2);
            };
            uint64_t w = table[512], cube = table[1536];
            defines[@"PRUNE_OCTET"] = @1;
            defines[@"PRUNE_ALPHA"] = [NSString stringWithFormat:@"%uu", half(w+cube)];
            defines[@"PRUNE_BETA"] = [NSString stringWithFormat:@"%uu", half(w+p-cube)];
        }
        constants = [defines copy];
        auto code = compile(hw, source, constants);
        enter = pipeline(hw, code, @"slabEnter", height/8, 1024);
        square = pipeline(hw, code, @"slabSquare", aligned ? 512 : 1024, 1024);
        leave = pipeline(hw, code, @"slabLeave", height/8, 1024);
        printf("SETUP scalar %u shared=%lu/%lu/%lu\n", p, enter.kernel.staticThreadgroupMemoryLength,
               square.kernel.staticThreadgroupMemoryLength, leave.kernel.staticThreadgroupMemoryLength);
    }

    void encode(id<MTLComputeCommandEncoder> enc, Buffer input, Buffer slab, Buffer output) const {
        [enc setBuffer:input offset:0 atIndex:0];
        [enc setBuffer:slab offset:0 atIndex:1];
        [enc setBuffer:output offset:0 atIndex:2];
        [enc setBuffer:roots offset:0 atIndex:3];
        for (const auto *task : {&enter, &square, &leave}) {
            [enc setComputePipelineState:task->kernel];
            [enc dispatchThreadgroups:MTLSizeMake(task->groups,1,1)
                 threadsPerThreadgroup:MTLSizeMake(task->threads,1,1)];
        }
    }
};

struct ScalarProgram {
    id<MTLLibrary> reduction;
    Stage lift, padding, seams, tiles;
    std::vector<ScalarField> fields, pruned;

    ScalarProgram(Hardware& hw, NSString *folder, std::string_view prune = {}) {
        auto read = [&](NSString *name) {
            return readSource([folder stringByAppendingPathComponent:name]);
        };
        auto src = [NSString stringWithFormat:@"%@\n%@", read(@"prime_norm_window_reciprocal_scalar.metal"),
                    read(@"prime_norm_window_reciprocal_slab.metal")];
        if (prune == "sixteen" || prune == "aligned") {
            fields.reserve(3);
            fields.emplace_back(hw, src, 3942645761u, 2005499580u, prune);
            fields.emplace_back(hw, src, 4076863489u, 1717502447u, prune);
            fields.emplace_back(hw, src, 4194304001u, 2580763344u, prune);
            auto fold = read(@"prime_norm_window_reciprocal_sixteen.metal");
            const bool aligned = prune == "aligned";
            if (aligned) {
                auto staged = read(@"prime_norm_window_reciprocal_unitstage.metal");
                fold = [NSString stringWithFormat:@"#define UNIT_STAGED 1\n%@\n%@", fold, staged];
            }
            reduction = compile(hw, fold, nil);
            const unsigned length = aligned ? unitM : compactM;
            const unsigned live = aligned ? 4*length-1 : 4*length+1;
            lift = pipeline(hw, reduction, @"verifyLift", (live+255)/256, 256);
            padding = pipeline(hw, reduction, @"scalarPadding", (compactSize-live+255)/256, 256);
            seams = pipeline(hw, reduction, @"streamSeams", 1, 128);
            tiles = pipeline(hw, reduction, @"streamTiles", (length+compactTile-1)/compactTile, 256);
            return;
        }
        auto setup = [&](std::vector<ScalarField>& target, std::string_view mode) {
            target.reserve(3);
            target.emplace_back(hw, src, 2113929217u, 1793004870u, mode);
            target.emplace_back(hw, src, 2095054849u, 719307430u, mode);
            target.emplace_back(hw, src, 4076863489u, 1893955809u, mode);
        };
        bool matched = prune == "matched";
        setup(fields, matched ? prune : std::string_view{});
        if (!matched && !prune.empty()) setup(pruned, prune);
        auto code = [NSString stringWithFormat:@"%@\n%@\n%@", read(@"prime_norm_window_reciprocal_metal.metal"),
                     read(@"prime_norm_window_reciprocal_crt.metal"),
                     read(@"prime_norm_window_reciprocal_stream.metal")];
        auto defines = [NSMutableDictionary dictionaryWithObject:@1 forKey:@"FIXED_ZERO_SHIFT"];
        if (matched) defines[@"MATCHED_CENTER"] = @1;
        reduction = compile(hw, code, defines);
        lift = pipeline(hw, reduction, @"scalarLift", scalarSize/256, 256);
        padding = pipeline(hw, reduction, @"scalarPadding", (scalarSize-(4*production-1)+255)/256, 256);
        seams = pipeline(hw, reduction, @"streamSeams", 1, 128);
        tiles = pipeline(hw, reduction, @"streamTiles", (production+tile-1)/tile, 256);
    }
};

struct ScalarChain {
    Hardware hw;
    ScalarProgram plan;
    Trial fold;
    Buffer slab, failed;
    std::array<Buffer,3> residues;

    ScalarChain(NSString *folder, std::string_view prune)
        : hw(1), plan(hw, folder, prune), fold(hw, plan.reduction, production, true, 4*scalarSize),
          slab(storage(hw, 4*scalarSize)), failed(storage(hw, 4)) {
        for (auto& buffer : residues) buffer = storage(hw, 4*scalarSize);
        printf("MEMORY %u %lu\n", production, hw.device.currentAllocatedSize);
    }

    double run(unsigned count, unsigned factor, bool stream,
               const std::vector<ScalarField>& transforms) {
        @autoreleasepool {
            bool replayResidues = transforms.empty();
            auto error = static_cast<uint32_t*>(failed.contents);
            *error = 0;
            auto cmd = [hw.queue commandBuffer];
            auto enc = [cmd computeCommandEncoder];
            require(enc != nil, "missing scalar encoder");
            for (unsigned i = 0; i < transforms.size(); ++i)
                transforms[i].encode(enc, fold.digits, slab, residues[i]);
            auto dispatch = [&](const Stage& stage) {
                [enc setComputePipelineState:stage.kernel];
                [enc dispatchThreadgroups:MTLSizeMake(stage.groups,1,1)
                     threadsPerThreadgroup:MTLSizeMake(stage.threads,1,1)];
            };
            for (unsigned i = 0; i < 3; ++i) [enc setBuffer:residues[i] offset:0 atIndex:i];
            [enc setBuffer:(replayResidues ? fold.raw : fold.digits) offset:0 atIndex:3];
            [enc setBuffer:(stream ? slab : fold.raw) offset:0 atIndex:4];
            [enc setBuffer:failed offset:0 atIndex:5];
            Args args{production, count, factor, 0, fold.groups};
            if (stream) {
                [enc setBytes:&args length:sizeof(args) atIndex:6];
                [enc setBytes:fold.taps.data() length:count*sizeof(uint64_t) atIndex:7];
                [enc setBuffer:fold.edge offset:0 atIndex:8];
                dispatch(plan.padding);
                dispatch(plan.seams);
                dispatch(plan.tiles);
            } else {
                dispatch(plan.lift);
                fold.encode(enc, true, args);
            }
            [enc endEncoding];
            [cmd commit];
            [cmd waitUntilCompleted];
            if (cmd.error) throw std::runtime_error(cmd.error.localizedDescription.UTF8String);
            require(cmd.status == MTLCommandBufferStatusCompleted, "incomplete scalar square");
            double gpu = 1000*(cmd.GPUEndTime-cmd.GPUStartTime);
            require(gpu > 0 && !*error, "nonzero scalar padding or missing timestamp");
            // The final transform has released the slab. Keep the input
            // available for every parity read before recycling its storage.
            if (stream && !replayResidues) std::swap(slab, fold.digits);
            return gpu;
        }
    }

    double square(unsigned count, unsigned factor, unsigned& shift, bool alternative = false) {
        require(shift == 0, "scalar plan uses unshifted digits");
        // In a transform comparison both plans use the same streamed fold.
        bool compareTransforms = !plan.pruned.empty();
        const auto& fields = compareTransforms && alternative ? plan.pruned : plan.fields;
        return run(count, factor, compareTransforms || alternative, fields);
    }

    // The large constant row needs parity for its central coefficients.
    // The alternating row has negative odd coefficients and positive even ones.
    void checkRaw(bool compareStream) {
        auto digits = static_cast<int64_t*>(fold.digits.contents);
        auto raw = static_cast<const Word*>(fold.raw.contents);
        constexpr unsigned n = 2*production;
        for (bool alternating : {false, true}) {
            const int64_t d = (1ll << 35)+(alternating ? -1 : 1);
            for (unsigned j = 0; j < n; ++j) digits[j] = alternating && (j & 1) ? d : -d;
            unsigned count = compareStream && alternating ? 10 : 58;
            unsigned factor = alternating ? 6 : 3;
            reciprocal::fillTaps(fold.taps.data(), count, 101u);
            const auto& fields = plan.pruned.empty() ? plan.fields : plan.pruned;
            double gpu = run(count, factor, false, fields);
            for (unsigned k = 0; k <= 2*n; ++k) {
                unsigned terms = k >= 2*n-1 ? 0 : std::min(k+1, 2*n-1-k);
                __int128 value = __int128(d)*d*terms;
                if (alternating && (k & 1)) value = -value;
                if (reciprocal::detail::unpack(raw[k]) != value)
                    throw std::runtime_error("bad scalar coefficient at " + std::to_string(k));
            }
            printf("RAW %u %u %.6f\n", unsigned(alternating), 2*n+1, gpu);
            if (compareStream) {
                // The verified raw buffer can now hold the original input.
                auto source = static_cast<int64_t*>(fold.raw.contents);
                for (unsigned j = 0; j < n; ++j) source[j] = alternating && (j & 1) ? d : -d;
                auto result = static_cast<int64_t*>(slab.contents);
                std::fill_n(result, n, INT64_MAX);
                double check = run(count, factor, true, {});
                require(std::equal(digits, digits+n, result), "streamed reduction disagrees");
                printf("STREAM %u %u %u %.6f\n", count, factor, n, check);
            }
            fflush(stdout);
        }
    }
};
} // namespace
