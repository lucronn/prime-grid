#pragma once

#import <Foundation/Foundation.h>
#import <Metal/Metal.h>
#include "mersenne_radix_oracle.hpp"

#include <array>
#include <chrono>
#include <cstdio>
#include <random>
#include <stdexcept>
#include <string_view>
#include <thread>

namespace {
using oracle::Pair;
using Buffer = id<MTLBuffer>;
using Pipeline = id<MTLComputePipelineState>;
using Clock = std::chrono::steady_clock;
using namespace std::chrono_literals;
constexpr uint32_t prime = (1u << 31)-1;
constexpr unsigned maxPairs = 11u << 19;
static_assert(sizeof(Pair) == 8);

double elapsed(Clock::time_point start) {
    return std::chrono::duration<double, std::milli>(Clock::now()-start).count();
}

void require(bool ok, const char *message) {
    if (!ok) throw std::runtime_error(message);
}

Buffer allocate(id<MTLDevice> device, unsigned count) {
    Buffer result = [device newBufferWithLength:count*sizeof(Pair) options:MTLResourceStorageModeShared];
    require(result != nil, "buffer allocation failed");
    return result;
}

struct Hardware {
    id<MTLDevice> device = MTLCreateSystemDefaultDevice();
    id<MTLCommandQueue> queue = [device newCommandQueue];
    Buffer first, second;

    explicit Hardware(unsigned slots = maxPairs)
        : first(allocate(device, slots)), second(allocate(device, slots)) {
        require(queue != nil, "no Metal command queue");
    }
};

struct Stage {
    Pipeline kernel;
    unsigned groups, threads;
};

NSString *readSource(NSString *name) {
    NSError *error = nil;
    NSString *source = [NSString stringWithContentsOfFile:name encoding:NSUTF8StringEncoding error:&error];
    if (!source) throw std::runtime_error(error.localizedDescription.UTF8String);
    return source;
}

NSString *transformSource(NSString *directory, unsigned bits) {
    auto read = [&](NSString *name) {
        return readSource([directory stringByAppendingPathComponent:name]);
    };
    NSString *tail = read(@"mersenne_radix_tail.metal");
    if (bits == 31)
        return [NSString stringWithFormat:@"%@\n%@", tail, read(@"mersenne_radix_middle.metal")];
    require(bits == 61, "unsupported field");
    return [NSString stringWithFormat:@"#include <metal_stdlib>\nusing namespace metal;\n%@\n%@\n%@",
                     read(@"mersenne_radix_field61.metal"), read(@"mersenne_radix_middle61.metal"), tail];
}

id<MTLLibrary> compile(Hardware& hw, NSString *source, NSDictionary *defines) {
    MTLCompileOptions *options = [[MTLCompileOptions alloc] init];
    options.preprocessorMacros = defines;
    NSError *error = nil;
    auto lib = [hw.device newLibraryWithSource:source options:options error:&error];
    if (!lib) throw std::runtime_error(error.localizedDescription.UTF8String);
    return lib;
}

Stage pipeline(Hardware& hw, id<MTLLibrary> lib, NSString *name, unsigned groups, unsigned threads) {
    id<MTLFunction> fn = [lib newFunctionWithName:name];
    require(fn != nil, "missing kernel");
    NSError *failure = nil;
    Pipeline kernel = [hw.device newComputePipelineStateWithFunction:fn error:&failure];
    if (!kernel) throw std::runtime_error(failure.localizedDescription.UTF8String);
    require(kernel.maxTotalThreadsPerThreadgroup >= threads, "thread count exceeds device limit");
    require(kernel.staticThreadgroupMemoryLength <= hw.device.maxThreadgroupMemoryLength,
            "local memory exceeds device limit");
    return {kernel, groups, threads};
}

void fillWideRoots(Buffer roots, unsigned length) {
    struct Wide { uint64_t a, b; };
    constexpr uint64_t p = (1ull << 61)-1;
    Wide root{2012373484684548776,1762625266934443452};
    auto reduce = [](unsigned __int128 v) {
        uint64_t sum = (uint64_t(v) & p) + uint64_t(v >> 61);
        sum = (sum & p) + (sum >> 61);
        return sum >= p ? sum-p : sum;
    };
    auto multiply = [&](Wide x, Wide y) {
        unsigned __int128 a = x.a, b = x.b;
        return Wide{reduce(a*y.a + b*(p-y.b)), reduce(a*y.b + b*y.a)};
    };
    for (unsigned order = 1u << 20; order > length; order /= 2) root = multiply(root, root);
    auto *table = static_cast<Wide*>(roots.contents);
    table[0] = {1,0};
    for (unsigned i = 1; i < length; ++i) table[i] = multiply(table[i-1], root);
    require(table[length/2].a == p-1 && !table[length/2].b, "invalid wide root");
}

struct Plan {
    unsigned radix, width, height, lines, length, count;
    Buffer input, roots;
    Stage forward, middleIn, scalar, coupled{}, middleOut, inverse;

    Pair narrowRoot() const {
        Pair root{1435262842,1547865124};
        for (unsigned order = 1u << 20; order > length; order /= 2)
            root = oracle::detail::mul(root, root);
        return root;
    }

    Plan(Hardware& hw, NSString *source, unsigned r, unsigned w, unsigned bits = 31,
         Buffer shared = nil, unsigned area = 1u << 19)
        : radix(r), width(w), height(area/w), lines((r == 5 ? 2 : 1)*w),
          length(height*lines), count(r*length),
          input(shared ? shared : allocate(hw.device, count*(bits == 61 ? 2 : 1))),
          roots(allocate(hw.device, length*(bits == 61 ? 2 : 1))) {
        auto begin = Clock::now();
        if (bits == 61) {
            fillWideRoots(roots, length);
        } else {
            auto *table = static_cast<Pair*>(roots.contents);
            table[0] = {1,0};
            Pair root = narrowRoot();
            for (unsigned i = 1; i < length; ++i)
                table[i] = oracle::detail::mul(table[i-1], root);
            require(table[length/2] == Pair{prime-1,0}, "incorrect root order");
        }
        double tableMs = elapsed(begin);
        begin = Clock::now();
        auto lib = compile(hw, source, @{@"RADIX":@(radix), @"W":@(width), @"H":@(height),
                                        @"B":@(lines), @"L":@(length), @"FIELD_BITS":@(bits)});
        bool quadratic = r == 5 && bits == 31;
        forward = pipeline(hw, lib, @"width_in", count/width, width/2);
        middleIn = pipeline(hw, lib, @"middle_in", width*height/128, 128);
        scalar = pipeline(hw, lib, @"scalar_tail", (lines/2+1)*(quadratic ? 1 : r), height/2);
        if (quadratic) coupled = pipeline(hw, lib, @"quadratic_tail", lines, height/2);
        middleOut = pipeline(hw, lib, @"middle_out", width*height/128, 128);
        inverse = pipeline(hw, lib, @"width_out", count/width, width/2);
        printf("SETUP %u %u field=%u H=%u roots_ms=%.3f compile_ms=%.3f tail_bytes=%lu\n",
               radix, width, bits, height, tableMs, elapsed(begin),
               (quadratic ? coupled : scalar).kernel.staticThreadgroupMemoryLength);
    }

    unsigned address(unsigned row, unsigned j) const {
        unsigned stride = length/width;
        return row*length + (j % stride)*width + j/stride;
    }

    void encode(Hardware& hw, id<MTLComputeCommandEncoder> enc, Buffer result,
                unsigned firstStage = 0, unsigned endStage = 5) const {
        auto launch = [&](const Stage& s, Buffer from, Buffer to) {
            [enc setComputePipelineState:s.kernel];
            [enc setBuffer:from offset:0 atIndex:0];
            [enc setBuffer:to offset:0 atIndex:1];
            [enc setBuffer:roots offset:0 atIndex:2];
            [enc dispatchThreadgroups:MTLSizeMake(s.groups,1,1)
                threadsPerThreadgroup:MTLSizeMake(s.threads,1,1)];
        };
        for (unsigned phase = firstStage; phase < endStage; ++phase) {
            switch (phase) {
                case 0: launch(forward, input, hw.first); break;
                case 1: launch(middleIn, hw.first, hw.second); break;
                case 2:
                    launch(scalar, hw.second, hw.first);
                    if (coupled.kernel) launch(coupled, hw.second, hw.first);
                    break;
                case 3: launch(middleOut, hw.first, hw.second); break;
                case 4: launch(inverse, hw.second, result); break;
            }
        }
    }
};
} // namespace
