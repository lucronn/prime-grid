#pragma once

#include "prime_norm_window_reciprocal_sixteenbench.hpp"
#include "prime_norm_window_reciprocal_unitinput.hpp"
#include "prime_norm_window_reciprocal_unitlayout.hpp"

namespace {
constexpr unsigned unitStrip = 64;
constexpr unsigned unitGroups = unitM/256;
constexpr unsigned unitDigits = 2*unitM;
constexpr unsigned handoffGroups = 4096/(2*unitStrip);
// One rolling state and thirteen six-word boundary records per lane.
constexpr unsigned handoffBytes = handoffGroups*1024*(33+13*6)*sizeof(uint32_t);

// Both plans consume the same physical input row, roots, multiplier and
// random thresholds. Only the last inverses and the reduction differ.
struct UnitPair {
    Hardware& hw;
    const ScalarProgram& plan;
    Stage enter, column, lead, follow;
    Buffer digits, natural, packed, edges, status, scratch;
    std::array<Buffer, 3> slabs;

    UnitPair(Hardware& device, const ScalarProgram& program, Stage entry, Stage terminal,
             const paired::UnitInput& input, Stage first = {}, Stage second = {})
        : hw(device), plan(program), enter(entry), column(terminal), lead(first), follow(second),
          digits(storage(hw, 4*compactSize)),
          natural(first.kernel ? nil : storage(hw, 4*input.table.size())),
          packed(storage(hw, 4*paired::unitTableWords(unitStrip))),
          edges(storage(hw, 23*32)), status(storage(hw, 4)),
          scratch(first.kernel ? storage(hw, handoffBytes) : nil) {
        static_assert(unitDigits*8 <= compactSize*4 && unitM%256 == 0);
        require(input.table.size() == 68*unitGroups && plan.tiles.groups == unitGroups,
                "wrong aligned table geometry");
        for (auto& slab : slabs) slab = storage(hw, 4*compactSize);
        if (natural)
            std::copy(input.table.begin(), input.table.end(), static_cast<uint32_t*>(natural.contents));
        paired::storeUnitTable(static_cast<uint32_t*>(packed.contents), input.table, unitStrip);
    }

    int64_t *row() const { return static_cast<int64_t*>(digits.contents); }

    const char *label(bool candidate) const {
        if (lead.kernel) return candidate ? "handoff" : "column";
        return candidate ? "column" : "staged";
    }

    double dispatch(bool candidate, const std::array<uint64_t, 9>& taps, unsigned factor) {
        @autoreleasepool {
            const bool fused = candidate || lead.kernel;
            auto failed = static_cast<uint32_t*>(status.contents);
            *failed = 0;
            auto cmd = [hw.queue commandBuffer];
            auto enc = [cmd computeCommandEncoder];
            require(enc != nil, "missing aligned encoder");
            auto launch = [&](const Stage& stage) {
                [enc setComputePipelineState:stage.kernel];
                [enc dispatchThreadgroups:MTLSizeMake(stage.groups,1,1)
                     threadsPerThreadgroup:MTLSizeMake(stage.threads,1,1)];
            };
            [enc setBuffer:digits offset:0 atIndex:0];
            for (unsigned j = 0; j < 3; ++j) {
                [enc setBuffer:slabs[j] offset:0 atIndex:1+j];
                [enc setBuffer:plan.fields[j].roots offset:0 atIndex:4+j];
            }
            launch(enter);
            // Entry consumed the entire input. With separate inverses, use
            // that buffer for the first field, then recycle each freed slab.
            for (unsigned j = 0; j < 3; ++j) {
                const auto& field = plan.fields[j];
                [enc setBuffer:slabs[j] offset:0 atIndex:1];
                [enc setBuffer:field.roots offset:0 atIndex:3];
                launch(field.square);
                if (!fused) {
                    [enc setBuffer:digits offset:0 atIndex:2];
                    launch(field.leave);
                    std::swap(digits, slabs[j]);
                }
            }
            Args args{unitM, 9, factor, 0, unitGroups};
            for (unsigned j = 0; j < 3; ++j) [enc setBuffer:slabs[j] offset:0 atIndex:j];
            [enc setBuffer:(fused ? packed : natural) offset:0 atIndex:3];
            [enc setBuffer:digits offset:0 atIndex:4];
            [enc setBuffer:status offset:0 atIndex:5];
            [enc setBytes:&args length:sizeof(args) atIndex:6];
            [enc setBytes:taps.data() length:sizeof(taps) atIndex:7];
            [enc setBuffer:edges offset:0 atIndex:8];
            if (fused) {
                for (unsigned j = 0; j < 3; ++j)
                    [enc setBuffer:plan.fields[j].roots offset:0 atIndex:9+j];
                if (lead.kernel && candidate) {
                    // Both dispatches consume the same slabs and output row.
                    // The serial encoder orders the scratch write before its read.
                    [enc setBuffer:scratch offset:0 atIndex:12];
                    launch(lead);
                    launch(follow);
                } else {
                    launch(column);
                }
            } else {
                launch(plan.padding);
                launch(plan.seams);
                launch(plan.tiles);
            }
            [enc endEncoding];
            [cmd commit];
            [cmd waitUntilCompleted];
            if (cmd.error) throw std::runtime_error(cmd.error.localizedDescription.UTF8String);
            require(cmd.status == MTLCommandBufferStatusCompleted, "incomplete aligned square");
            double gpu = 1000*(cmd.GPUEndTime-cmd.GPUStartTime);
            require(gpu > 0 && !*failed, "nonzero aligned padding or missing timestamp");
            return gpu;
        }
    }

    void checkTerminals(bool candidate) {
        // At u=3, (L+1)^2 = -L mod P. The stored square root
        // (L+1)*sqrt(L) must yield exactly -L then +L.
        std::vector<int64_t> signedRow(unitDigits);
        signedRow[unitM/2] = signedRow[unitM+unitM/2] = 1;
        paired::storeUnitRow(row(), signedRow);
        for (int sign : {-1, 1}) {
            double gpu = dispatch(candidate, {3}, 1);
            paired::loadUnitRow(signedRow, row());
            require(signedRow[unitM] == sign, "incorrect terminal sign");
            signedRow[unitM] = 0;
            require(std::all_of(signedRow.begin(), signedRow.end(), [](auto x) { return x == 0; }),
                    "noncanonical terminal row");
            printf("TERMINAL %s %d %u %.6f\n", label(candidate), sign, unitDigits, gpu);
        }
    }

    void run(const paired::UnitInput& input, bool checkOnly, bool reverse) {
        for (bool candidate : {false, true}) checkTerminals(candidate);
        printf("MEMORY paired %lu\n", hw.device.currentAllocatedSize);
        constexpr unsigned steps = 2;
        const unsigned factor = checkOnly ? 6 : 1;
        std::vector<int64_t> endpoint;
        for (int trial = -1; trial < (checkOnly ? 0 : 8); ++trial) {
            for (int slot = 0; slot < 2; ++slot) {
                bool candidate = bool(slot) ^ reverse ^ (trial >= 0 && (trial&1));
                paired::storeUnitRow(row(), input.row);
                auto began = Clock::now();
                double gpu = 0;
                for (unsigned step = 0; step < steps; ++step)
                    gpu += dispatch(candidate, input.taps, factor);
                double wall = elapsed(began);
                if (trial < 0) {
                    auto verify = Clock::now();
                    std::vector<int64_t> output;
                    paired::loadUnitRow(output, row());
                    input.check(output.data(), factor, steps);
                    double checked = elapsed(verify);
                    if (endpoint.empty()) endpoint.assign(row(), row()+unitDigits);
                    else require(std::equal(endpoint.begin(), endpoint.end(), row()), "aligned endpoint mismatch");
                    printf("ORACLE %s %u %u %.6f %.6f\n", label(candidate), factor, steps, gpu, checked);
                } else {
                    require(std::equal(endpoint.begin(), endpoint.end(), row()), "aligned endpoint mismatch");
                    printf("WIDTH %d %s %u %.6f %.6f\n", trial, label(candidate), steps, gpu, wall);
                }
                fflush(stdout);
            }
            if (trial >= 0) std::this_thread::sleep_for(240ms);
        }
    }
};

void compareAligned(NSString *folder, unsigned seed, bool checkOnly, bool reverse, bool compileOnly,
                    bool handoff = false) {
    Hardware hw(1);
    ScalarProgram plan(hw, folder, "aligned");
    auto lib = sharedTransforms(hw, folder, plan, unitStrip, handoff);
    auto entry = pipeline(hw, lib, @"sharedEnter", 512, 512);
    auto column = pipeline(hw, lib, @"unitColumn", 4096/unitStrip, 1024);
    printf("SETUP stream staged shared=%lu/%lu\n", plan.seams.kernel.staticThreadgroupMemoryLength,
           plan.tiles.kernel.staticThreadgroupMemoryLength);
    printf("SETUP shared column %u shared=%lu/%lu\n", unitStrip, entry.kernel.staticThreadgroupMemoryLength,
           column.kernel.staticThreadgroupMemoryLength);
    Stage lead{}, follow{};
    if (handoff) {
        lead = pipeline(hw, lib, @"unitLead", handoffGroups, 1024);
        follow = pipeline(hw, lib, @"unitFollow", handoffGroups, 1024);
        printf("SETUP handoff %u %u %u shared=%lu/%lu\n", unitStrip, handoffGroups, handoffBytes,
               lead.kernel.staticThreadgroupMemoryLength, follow.kernel.staticThreadgroupMemoryLength);
    }
    if (compileOnly) return;
    const paired::UnitInput input(seed);
    UnitPair pair(hw, plan, entry, column, input, lead, follow);
    pair.run(input, checkOnly, reverse);
}
} // namespace
