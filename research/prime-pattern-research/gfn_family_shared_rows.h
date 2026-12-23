// Four provisional spans. The caller supplies immutable attached checkpoints,
// separate local verdicts and checked, fixed-width correction records.
#pragma once
#include "gfn_rectangular_rows.h"

namespace shared_rows {
using Word = rectangular::FixedWord<108>;
using rectangular::Bits;
constexpr int width = 3102;
constexpr int first = 100;
constexpr int interiors = 338;
constexpr int shift = first + interiors;
constexpr int low_run = 23;
constexpr int high_run = 72;
static_assert(first + interiors*width == rectangular::span);
static_assert((shift-1)%low_run == 0 && (width-shift)%high_run == 0);
static_assert(width + interiors + 2 <= int(sizeof(Word)*8));

struct Corrections {
    Word local, weighted;
};

inline Corrections corrections(const Bits& data) {
    Corrections sums;
    int position = 0;
    for (int i = 0; i <= interiors; ++i) {
        const int length = i ? width : first;
        const Word chunk = Word::read(data, position, length);
        sums.local.accumulate(1, chunk, 1);
        sums.weighted.accumulate(2, chunk, 1);
        position += length;
    }
    return sums;
}

enum Slot {
    seed, end1, end2, end3, end4, record1, record2, record3, record4,
    joint, bridge, both, low, high, result, slots
};

inline void disjoint(std::array<uintptr_t, slots> addresses, uintptr_t bytes) {
    std::sort(addresses.begin(), addresses.end());
    if (!bytes || !addresses.front() || addresses.back() > UINTPTR_MAX-(bytes-1))
        throw std::invalid_argument("invalid image extent");
    for (int i = 1; i < slots; ++i)
        if (addresses[i]-addresses[i-1] < bytes)
            throw std::invalid_argument("overlapping shared scan images");
}

// A true verdict still needs the caller's local, linkage and nonzero tests.
// The result slot holds the saved factor only until both caches are complete.
template<class Engine>
bool compare(Engine& ops, const std::array<Word,4>& terms) {
    Word sum;
    for (const auto& c : terms) sum.accumulate(1, c, 1);
    ops.multiply(joint, record1, record2);
    ops.multiply(joint, joint, record3);
    ops.multiply(joint, joint, record4);
    ops.multiply(bridge, end1, end2);
    ops.multiply(bridge, bridge, end3);
    ops.multiply(both, joint, bridge);
    rectangular::cache_run(ops, both, low, result, low_run);
    rectangular::cache_run(ops, joint, high, result, high_run);

    const int top = std::max({sum.top(), shift, width-high_run});
    bool initialized = false;
    auto inject = [&](int operand) {
        if (initialized) ops.multiply(result, result, operand);
        else ops.copy(result, operand);
        initialized = true;
    };
    for (int bit = top; bit >= 0; --bit) {
        if (bit < top) ops.square(result, sum.bit(bit));
        else if (sum.bit(bit)) {
            ops.three(result);
            initialized = true;
        }
        if (bit == shift) inject(seed);
        if (bit >= shift && bit < width && (width-bit)%high_run == 0) inject(high);
        if (bit >= 1 && bit < shift && (shift-bit)%low_run == 0) inject(low);
        if (bit == 0) inject(bridge);
        if (!initialized) throw std::logic_error("empty shared scan head");
    }
    return ops.same(result, end4);
}
} // namespace shared_rows
