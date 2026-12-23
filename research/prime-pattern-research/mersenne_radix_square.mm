#include "mersenne_radix_plan.hpp"
#include "mersenne_radix_integer.hpp"

#include <algorithm>
#include <cstring>

namespace {
constexpr unsigned target = 409909919;

struct Workspace {
    unsigned divisor, exponent, area;
    Hardware hw;
    Buffer narrow, wide;
    NSString *source31, *source61, *carry;

    Workspace(NSString *folder, unsigned scale)
        : divisor(scale), exponent((target/(scale*scale)) | 1), area((1u << 19)/(scale*scale)),
          hw(22*area), narrow(allocate(hw.device, 11*area)), wide(allocate(hw.device, 22*area)),
          source31(transformSource(folder, 31)), source61(transformSource(folder, 61)),
          carry(readSource([folder stringByAppendingPathComponent:@"mersenne_radix_carry.metal"])) {}
};

struct Counts {
    uint32_t corrections, near, spills, overflow;
    uint32_t sumInput, sumOutput;

    unsigned mismatch() const {
        unsigned input = sumInput%8191;
        return (sumOutput%8191 + 8191 - input*input%8191) % 8191;
    }
};

struct Square {
    Workspace& workspace;
    Plan small, large;
    Buffer metadata, digits, counters;
    Stage weight, combine, propagate, closeCycle;

    unsigned index(unsigned pair) const {
        return small.address(pair % small.radix, pair % small.length);
    }

    unsigned step(unsigned bits) const {
        for (unsigned i = 0; i < bits; ++i)
            if ((2*small.count*i) % bits == workspace.exponent % bits) return i;
        throw std::runtime_error("invalid weight step");
    }

    void makeMetadata() {
        unsigned n = 2*small.count;
        unsigned p = workspace.exponent;
        unsigned step31 = step(31), step61 = step(61), step13 = step(13);
        auto origin = [&](unsigned j) { return unsigned((uint64_t(j)*p+n-1)/n); };
        auto descriptor = [&](unsigned j) {
            unsigned e = origin(j), width = origin(j+1)-e;
            require(width >= 35 && width <= 40, "unexpected width");
            unsigned left = (e%31 + 31 - j*step31%31) % 31;
            unsigned right = (e%61 + 61 - j*step61%61) % 61;
            return left | (right << 5) | ((width-32) << 11);
        };
        auto *values = static_cast<Pair*>(metadata.contents);
        for (unsigned t = 0; t < small.count; ++t) {
            unsigned j = t;
            if (2*origin(j) != origin(2*t)) j += small.count;
            require(2*origin(j) == origin(2*t) + (j >= small.count ? p : 0),
                    "missing parity source");
            unsigned parityDigit = 2*index(j/2) + j%2;
            unsigned checkShift = (origin(2*t)%13 + 13 - 2*t*step13%13) % 13;
            values[index(t)] = {descriptor(2*t) | (descriptor(2*t+1) << 16),
                                parityDigit | (checkShift << 24)};
        }
    }

    Square(Workspace& ws, unsigned r, unsigned width)
        : workspace(ws),
          small(ws.hw, ws.source31, r, width/ws.divisor, 31, ws.narrow, ws.area),
          large(ws.hw, ws.source61, r, width/ws.divisor, 61, ws.wide, ws.area),
          metadata(allocate(ws.hw.device, small.count)), digits(allocate(ws.hw.device, 2*small.count)),
          counters(allocate(ws.hw.device, 3)) {
        auto begin = Clock::now();
        auto lib = compile(ws.hw, ws.carry, @{@"RADIX":@(r), @"L":@(small.length),
                                             @"W":@(small.width), @"CHECK_STEP":@(step(13))});
        unsigned groups = small.count/128;
        weight = pipeline(ws.hw, lib, @"weight", groups, 128);
        combine = pipeline(ws.hw, lib, @"combine", groups, 128);
        propagate = pipeline(ws.hw, lib, @"propagate", groups, 128);
        closeCycle = pipeline(ws.hw, lib, @"close_cycle", groups, 128);
        require(weight.kernel.threadExecutionWidth == 32 && combine.kernel.threadExecutionWidth == 32,
                "expected 32-lane checksum reductions");
        double buildMs = elapsed(begin);
        begin = Clock::now();
        makeMetadata();
        printf("CARRY %u compile_ms=%.3f metadata_ms=%.3f\n", r, buildMs, elapsed(begin));
    }

    void prepare(const integer::Words& input) {
        auto begin = Clock::now();
        std::vector<int64_t> x(2*small.count);
        integer::balanced(input, workspace.exponent, x);
        auto *dest = static_cast<int64_t*>(digits.contents);
        for (unsigned t = 0; t < small.count; ++t) {
            unsigned address = 2*index(t);
            dest[address] = x[2*t];
            dest[address+1] = x[2*t+1];
        }
        printf("PREPARE %u %.3f\n", small.radix, elapsed(begin));
    }

    void compare(const integer::Words& expected, Buffer result, const char *name) const {
        auto begin = Clock::now();
        std::vector<int64_t> answer(2*small.count);
        integer::balanced(expected, workspace.exponent, answer);
        auto *out = static_cast<const int64_t*>(result.contents);
        for (unsigned t = 0; t < small.count; ++t) {
            unsigned address = 2*index(t);
            for (unsigned lane : {0u,1u}) {
                if (out[address+lane] != answer[2*t+lane]) {
                    fprintf(stderr, "radix=%u test=%s position=%u got=%lld expected=%lld\n",
                            small.radix, name, 2*t+lane, out[address+lane], answer[2*t+lane]);
                    throw std::runtime_error("GMP comparison failed");
                }
            }
        }
        printf("MATCH %u %s %u compare_ms=%.3f\n", small.radix, name, 2*small.count, elapsed(begin));
    }

    Counts run(const char *name, unsigned trial, unsigned start = 0, unsigned stop = 4,
               bool feedback = false) const {
        @autoreleasepool {
            auto begin = Clock::now();
            Hardware& hw = workspace.hw;
            if (!start) std::memset(counters.contents, 0, sizeof(Counts));
            auto cmd = [hw.queue commandBuffer];
            auto enc = [cmd computeCommandEncoder];
            require(enc != nil, "missing encoder");
            auto carryStage = [&](const Stage& stage, Buffer first) {
                [enc setComputePipelineState:stage.kernel];
                [enc setBuffer:first offset:0 atIndex:0];
                [enc setBuffer:metadata offset:0 atIndex:1];
                [enc setBuffer:workspace.narrow offset:0 atIndex:2];
                [enc setBuffer:workspace.wide offset:0 atIndex:3];
                [enc setBuffer:hw.first offset:0 atIndex:4];
                [enc setBuffer:hw.second offset:0 atIndex:5];
                [enc setBuffer:counters offset:0 atIndex:6];
                [enc dispatchThreadgroups:MTLSizeMake(stage.groups,1,1)
                    threadsPerThreadgroup:MTLSizeMake(stage.threads,1,1)];
            };
            if (!start) carryStage(weight, digits);
            if (start <= 1 && stop > 1) small.encode(hw, enc, workspace.narrow);
            if (start <= 2 && stop > 2) large.encode(hw, enc, workspace.wide);
            if (stop == 4) {
                carryStage(combine, digits);
                carryStage(propagate, digits);
                carryStage(closeCycle, feedback ? digits : workspace.wide);
            }
            [enc endEncoding];
            [cmd commit];
            [cmd waitUntilCompleted];
            if (cmd.error) throw std::runtime_error(cmd.error.localizedDescription.UTF8String);
            require(cmd.status == MTLCommandBufferStatusCompleted, "incomplete square");
            Counts events;
            std::memcpy(&events, counters.contents, sizeof(events));
            double gpu = 1000*(cmd.GPUEndTime-cmd.GPUStartTime);
            double wall = elapsed(begin);
            require(gpu > 0, "missing GPU timestamp");
            unsigned discrepancy = stop == 4 ? events.mismatch() : 0;
            printf("SAMPLE %s %u %u %u %u %.6f %.6f %u %u %u %u %u\n",
                   name, trial, small.radix, small.width, start, gpu, wall,
                   events.corrections, events.near, events.spills, events.overflow, discrepancy);
            if (events.near || events.overflow || discrepancy)
                require(std::string_view(name) == "stress" || std::string_view(name) == "alias",
                        "unsafe reconstruction, checksum mismatch or unresolved carry");
            return events;
        }
    }

    void silentAlias() {
        // Even digits have symmetric random signs. Their products all add
        // at coefficient zero, overwhelming both the usual CRT and parity.
        const unsigned p = workspace.exponent, n = 2*small.count;
        integer::Words bits((p+63)/64);
        int64_t magnitude = (int64_t(13) << 31)*workspace.divisor;
        std::mt19937 rng(141421);
        std::vector<int64_t> symmetric(small.count/2+1);
        for (auto& d : symmetric) d = (rng() & 1) ? magnitude : -magnitude;
        symmetric[0] = magnitude;
        unsigned pos = 0;
        int64_t carry = 0;
        for (unsigned i = 0; i < n; ++i) {
            unsigned end = unsigned((uint64_t(i+1)*p+n-1)/n);
            unsigned width = end-pos;
            unsigned j = i/2;
            int64_t d = (i&1) ? 0 : symmetric[std::min(j, small.count-j)];
            int64_t value = d+carry;
            uint64_t chunk = uint64_t(value) & ((1ull << width)-1);
            bits[pos/64] |= chunk << (pos%64);
            if (pos%64 + width > 64) bits[pos/64+1] |= chunk >> (64-pos%64);
            carry = value >> width;
            pos = end;
        }
        require(bits[0] && (carry == -1 || carry == 0), "invalid cyclic input");
        bits[0] += carry;
        prepare(bits);
        Counts events = run("alias", 0);
        require(!events.near && !events.corrections && !events.spills && !events.overflow,
                "alias control triggered a legacy guard");
        // Check that the rejected result differs from GMP by exactly -2Q.
        auto expected = integer::square(bits, p);
        constexpr unsigned __int128 delta =
            static_cast<unsigned __int128>(2)*prime*((1ull << 61)-1);
        require(events.mismatch() == 8191 - delta%8191, "unexpected alias syndrome");
        unsigned __int128 borrow = delta;
        for (auto& word : expected) {
            if (!borrow) break;
            uint64_t sub = uint64_t(borrow);
            borrow = (borrow >> 64) + (word < sub);
            word -= sub;
        }
        require(!borrow, "unexpected wrap in alias control");
        compare(expected, workspace.wide, "rejected_minus_2Q");
    }

    void check(const integer::Words& input, const integer::Words& square,
               const integer::Words& fourth) {
        if (small.radix == 5) {
            // Coherent digits deliberately exceed the reconstruction window.
            auto *x = static_cast<int64_t*>(digits.contents);
            std::fill_n(x, 2*small.count, -(int64_t(1) << 34)*workspace.divisor);
            auto events = run("stress", 0);
            require(events.near && events.corrections, "missing stress flags");
            silentAlias();
        }
        prepare(input);
        run("chain", 1, 0, 4, true);
        compare(square, digits, "first");
        run("chain", 2, 0, 4, true);
        compare(fourth, digits, "second");
        prepare(input);
        run("warm", 0);
        compare(square, workspace.wide, "restart");
    }
};

void benchmark(NSString *folder, bool reduced, bool repeat, bool swap, bool same) {
    unsigned scale = reduced ? 8 : 1;
    unsigned exponent = (target/(scale*scale)) | 1;
    unsigned seed = repeat ? 409909919u : 332268407u;
    auto begin = Clock::now();
    auto x = integer::input(exponent, seed);
    double genMs = elapsed(begin);
    begin = Clock::now();
    auto square = integer::square(x, exponent);
    double squareMs = elapsed(begin);
    begin = Clock::now();
    auto fourth = integer::square(square, exponent);
    printf("REFERENCE p=%u seed=%u generate_ms=%.2f square_ms=%.2f next_ms=%.2f\n",
           exponent, seed, genMs, squareMs, elapsed(begin));
    Workspace ws(folder, scale);
    printf("DEVICE %s\n", ws.hw.device.name.UTF8String);
    Square ten(ws, 5, (same || swap) ? 512 : 1024);
    Square eleven(ws, 11, swap ? 1024 : 512);
    ten.check(x, square, fourth);
    eleven.check(x, square, fourth);
    printf("ALLOCATED %lu\n", ws.hw.device.currentAllocatedSize);

    unsigned blocks = reduced ? 2 : 6;
    for (unsigned block = 0; block < blocks; ++block) {
        for (unsigned pos = 0; pos < 4; ++pos) {
            bool useTen = (pos == 0 || pos == 3) != ((block % 2 != 0) != repeat);
            auto& plan = useTen ? ten : eleven;
            plan.run("timed", block);
        }
        std::this_thread::sleep_for(300ms);
    }
    for (unsigned i = 0; i < (reduced ? 2u : 4u); ++i) {
        auto& plan = ((i == 0 || i == 3) != repeat) ? ten : eleven;
        for (unsigned phase = 0; phase < 4; ++phase) plan.run("profile", i, phase, phase+1);
        plan.compare(square, ws.wide, "profile");
        std::this_thread::sleep_for(150ms);
    }
}
} // namespace

int main(int argc, char **argv) {
    @autoreleasepool {
        try {
            require(argc >= 2, "pass the Metal directory");
            bool reduced = false, repeat = false, swap = false, same = false;
            for (int i = 2; i < argc; ++i) {
                std::string_view option = argv[i];
                if (option == "--small") reduced = true;
                else if (option == "--repeat") repeat = true;
                else if (option == "--swap") swap = true;
                else if (option == "--same") same = true;
                else throw std::runtime_error("unrecognized option");
            }
            require(!swap || !same, "choose only one layout mode");
            benchmark([NSString stringWithUTF8String:argv[1]], reduced, repeat, swap, same);
        } catch (const std::exception& error) {
            fprintf(stderr, "%s\n", error.what());
            return 1;
        }
    }
    return 0;
}
