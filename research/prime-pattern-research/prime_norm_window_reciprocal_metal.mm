#include "prime_norm_window_reciprocal_device.hpp"

namespace {

void benchmark(NSString *directory, std::string_view mode) {
    unsigned seed = 4613790u, orderMask = 0;
    if (mode == "--replicate") {
        seed = 166096405u;
        orderMask = 3;
    } else if (mode == "--reverse") {
        seed = 332192809u;
        // Swapping widths alone reverses the complete four-plan order.
        orderMask = 1;
    }
    Hardware hw(1);
    auto source = readSource([directory stringByAppendingPathComponent:@"prime_norm_window_reciprocal_metal.metal"]);
    auto lib = compile(hw, source, @{});
    printf("DEVICE %s seed=%u\n", hw.device.name.UTF8String, seed);
    for (unsigned m : {121u, 254u, 513u}) {
        @autoreleasepool {
            Trial test(hw, lib, m);
            for (unsigned s = 0; s <= 5; ++s) {
                reciprocal::fillStress(static_cast<Word*>(test.raw.contents), m, seed+s, s);
                test.verify(seed+s, (s%2 ? 58 : 10), std::array{1u,3u,6u}[s%3], s);
            }
        }
    }
    if (mode == "--check") return;
    Trial test(hw, lib, production);
    printf("ALLOCATED %lu\n", hw.device.currentAllocatedSize);
    reciprocal::fillStress(static_cast<Word*>(test.raw.contents), production, seed, 3);
    test.verify(seed, 58, 6, 3);
    test.verify(seed, 10, 6, 3);
    reciprocal::fillSquare(static_cast<Word*>(test.raw.contents), production, seed);
    test.verify(seed, 58, 1, 0);
    test.verify(seed, 10, 1, 0);
    test.time(seed, orderMask);
}

} // namespace

int main(int argc, char **argv) {
    @autoreleasepool {
        try {
            std::string_view mode = argc == 3 ? argv[2] : "";
            require(argc == 2 || mode == "--check" || mode == "--replicate" || mode == "--reverse",
                    "invalid mode");
            benchmark([NSString stringWithUTF8String:argv[1]], mode);
        } catch (const std::exception& error) {
            fprintf(stderr, "%s\n", error.what());
            return 1;
        }
    }
    return 0;
}
