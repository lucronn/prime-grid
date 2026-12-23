#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <stdexcept>
#include <string>

namespace reciprocal {

struct Word {
    std::uint32_t lo, mid, hi;
};
static_assert(sizeof(Word) == 12);

namespace detail {

using Wide = __int128;
constexpr std::int64_t radix = std::int64_t{1} << 36;
constexpr std::int64_t halfRadix = radix / 2;
constexpr unsigned maxTaps = 58;
constexpr unsigned spill = maxTaps + 1;

inline Wide unpack(Word word) {
    const Wide high = static_cast<std::int32_t>(word.hi);
    return high * (Wide{1} << 64) + (std::uint64_t{word.mid} << 32) + word.lo;
}

// Stream three limbs down consecutive diagonals. The first split uses
// unsigned low limbs. The second split centers both low limbs.
struct Diagonals {
    std::int64_t pending = 0;
    std::int64_t high = 0;

    std::int64_t take(Wide value, std::int64_t offset) {
        const Wide rest = (value + offset) >> 36;
        const auto low = std::int64_t((value + offset) & (radix - 1)) - offset;
        const auto mid = std::int64_t((rest + offset) & (radix - 1)) - offset;
        const auto total = low + pending;
        pending = mid + high;
        high = std::int64_t((rest + offset) >> 36);
        return total;
    }
};

struct Emitter {
    Diagonals parts;
    std::int64_t previous = 0;

    std::int64_t digit(Wide value) {
        const auto total = parts.take(value, halfRadix);
        const auto quotient = (total + halfRadix) >> 36;
        const auto result = total - quotient * radix + previous;
        previous = quotient;
        return result;
    }
};

} // namespace detail

inline void check(const Word* raw, unsigned m, const std::uint64_t* taps, unsigned tapCount,
                  unsigned factor, unsigned shift, const std::int64_t* digits,
                  const std::uint32_t* bins, unsigned tile) {
    using namespace detail;
    if (m < 121 || !tile || !tapCount || tapCount > maxTaps || shift > 5 ||
        (factor != 1 && factor != 3 && factor != 6))
        throw std::runtime_error("invalid reciprocal fold parameters");
    for (unsigned j = 0; j < tapCount; ++j)
        if (taps[j] >= radix) throw std::runtime_error("tap exceeds 36 bits");

    const std::size_t length = m;
    const unsigned bits = 2 * shift;
    const unsigned mask = (1u << bits) - 1;
    const auto top = unpack(raw[4 * length]);
    if ((raw[0].lo & mask) || top < 0 || top > mask)
        throw std::runtime_error("invalid raw endpoints for the unshift");

    // Unlike the paired GPU tiles, the oracle streams both entire rows
    // without resetting at tile edges. Mirror each ring so taps see a
    // contiguous sequence from the newest coefficient to the oldest.
    auto fold = [&](std::size_t start, std::size_t stop, auto consume) {
        std::array<Diagonals, 4> streams{};
        std::array<std::int64_t, 2 * maxTaps> first{}, last{};
        const auto warmup = std::min<std::size_t>(start, tapCount + 1);
        for (auto i = start - warmup; i < stop; ++i) {
            std::array<std::int64_t, 4> row;
            for (unsigned r = 0; r < 4; ++r) {
                Wide value = 0;
                if (i < length) {
                    const auto pos = r * length + i;
                    // Arithmetic shift uses floor division even for a
                    // negative coefficient. The next residue crosses rows.
                    value = (unpack(raw[pos]) >> bits)
                          + (Wide(raw[pos + 1].lo & mask) << (36 - bits));
                }
                row[r] = streams[r].take(value, 0);
            }
            const auto head = maxTaps - 1 - i % maxTaps;
            first[head] = first[head + maxTaps] = row[0];
            last[head] = last[head + maxTaps] = row[3];
            if (i < start) continue;
            Wide lower = row[1] - row[3];
            Wide upper = row[2] - row[0];
            for (unsigned j = 0; j < tapCount; ++j) {
                lower -= Wide(taps[j]) * first[head + j];
                upper -= Wide(taps[j]) * last[head + j];
            }
            consume(i, factor * lower, factor * upper);
        }
    };

    // Precompute the wrap correction K from the top of the upper row.
    // The last three lower coefficients also seed the midpoint emitter.
    std::array<std::int64_t, spill + 2> wrap{};
    std::array<Wide, spill + 2 + maxTaps - 1> midpoint{};
    Emitter topCarry, upperCarry;
    fold(length - 3, length + wrap.size(), [&](std::size_t i, Wide lower, Wide upper) {
        if (i < length) {
            upperCarry.digit(lower);
            topCarry.digit(upper);
        } else {
            midpoint[i - length] = lower;
            wrap[i - length] = topCarry.parts.take(upper, halfRadix);
        }
    });
    wrap[0] += topCarry.previous;
    for (std::size_t i = 0; i < wrap.size(); ++i)
        for (unsigned j = 0; j < tapCount; ++j)
            midpoint[i + j] -= Wide(wrap[i]) * taps[j];

    Emitter lowerCarry;
    std::array<std::uint32_t, 256> counts{};
    auto compare = [&](std::size_t index, std::int64_t expected) {
        if (digits[index] != expected)
            throw std::runtime_error("digit " + std::to_string(index) + " expected "
                + std::to_string(expected) + " got " + std::to_string(digits[index]));
        const auto distance = std::abs(std::abs(expected) - radix / 4);
        ++counts[std::min<std::int64_t>(255, distance >> 26)];
    };
    fold(0, length, [&](std::size_t i, Wide lower, Wide upper) {
        if (i < wrap.size()) lower -= wrap[i];
        if (i < midpoint.size()) upper += midpoint[i];
        compare(i, lowerCarry.digit(lower));
        compare(length + i, upperCarry.digit(upper));
        if ((i + 1) % tile && i + 1 < length) return;
        const auto group = i / tile;
        for (unsigned k = 0; k < counts.size(); ++k) {
            const auto actual = bins[256 * group + k];
            if (actual != counts[k])
                throw std::runtime_error("tile " + std::to_string(group) + " bin "
                    + std::to_string(k) + " expected " + std::to_string(counts[k])
                    + " got " + std::to_string(actual));
        }
        counts.fill(0);
    });
}

} // namespace reciprocal
