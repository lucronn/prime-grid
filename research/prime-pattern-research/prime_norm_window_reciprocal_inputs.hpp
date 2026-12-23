#pragma once

// Include after the oracle's definition of reciprocal::Word.
#include <array>
#include <cstdint>
#include <cstdio>
#include <random>
#include <stdexcept>
#include <utility>

namespace reciprocal {
namespace input_detail {

using Wide = __int128_t;
constexpr Wide fieldProduct = ((Wide(1) << 31)-1)*((Wide(1) << 61)-1);
constexpr std::uint64_t radix = std::uint64_t(1) << 36;

inline Word pack(Wide x) {
    const auto bits = static_cast<__uint128_t>(x);
    return {std::uint32_t(bits), std::uint32_t(bits >> 32), std::uint32_t(bits >> 64)};
}

inline void checkLength(unsigned m) {
    if (!m || m > 4613789) throw std::invalid_argument("invalid reciprocal input length");
}

// Uniform over all multiples of 2^bits strictly between -Q and Q.
inline Wide stressValue(std::mt19937_64& rng, unsigned bits) {
    const Wide limit = (fieldProduct-1) >> bits;
    Wide draw;
    do {
        const Wide high = rng() & ((std::uint64_t(1) << (29-bits))-1);
        draw = (high << 64) + rng();
    } while (draw > 2*limit);
    return (draw-limit)*(Wide(1) << bits);
}

}  // namespace input_detail

inline unsigned fillSquare(Word* raw, unsigned m, unsigned seed) {
    using input_detail::Wide;
    input_detail::checkLength(m);
    const unsigned n = 2*m;
    const unsigned period = (seed & 1) ? 32 : 16;
    const unsigned mask = period-1;
    std::mt19937_64 rng(seed);
    std::array<std::int64_t, 32> digits{};
    // One magnitude per stratum. Even at the upper edges their mean
    // square is at most (17*33)/(6*16*16) times the half-radix squared.
    const std::uint64_t width = input_detail::radix/(2*period);
    for (unsigned i = 0; i < period; ++i) {
        const auto magnitude = std::int64_t(i*width + (rng() & (width-1)));
        const auto nonzero = magnitude ? magnitude : 1;
        digits[i] = (rng() & 1) ? nonzero : -nonzero;
        std::swap(digits[i], digits[rng() % (i+1)]);
    }
    Wide energy = 0;
    for (unsigned i = 0; i < period; ++i) {
        const unsigned count = n/period + (i < n%period);
        energy += Wide(digits[i])*digits[i]*count;
    }
    if (energy >= input_detail::fieldProduct) throw std::logic_error("square energy exceeds CRT range");
    std::printf("INPUT square m=%u seed=%u period=%u energy/Q=%.9f\n", m, seed, period,
                double(energy)/double(input_detail::fieldProduct));

    // For each residue, moving forward one period adds exactly one
    // full cycle of products. Reverse the input for the falling half.
    for (unsigned reverse = 0; reverse < 2; ++reverse) {
        auto digit = [&](unsigned i) { return digits[(reverse ? n-1-i : i) & mask]; };
        std::array<Wide, 32> coeff{}, cycle{};
        for (unsigned r = 0; r < period; ++r) {
            for (unsigned j = 0; j < period; ++j) {
                const Wide product = Wide(digit(j))*digit((r-j) & mask);
                cycle[r] += product;
                if (j <= r) coeff[r] += product;
            }
        }
        for (unsigned k = 0; k < n-reverse; ++k) {
            const unsigned r = k & mask;
            raw[reverse ? 2*n-2-k : k] = input_detail::pack(coeff[r]);
            coeff[r] += cycle[r];
        }
    }
    raw[2*n-1] = raw[2*n] = {};
    return period;
}

inline void fillStress(Word* raw, unsigned m, unsigned seed, unsigned shift) {
    input_detail::checkLength(m);
    if (shift > 5) throw std::invalid_argument("invalid reciprocal input shift");
    std::mt19937_64 rng((std::uint64_t(1) << 32) + seed);
    raw[0] = input_detail::pack(input_detail::stressValue(rng, 2*shift));
    for (unsigned i = 1; i < 4*m; ++i)
        raw[i] = input_detail::pack(input_detail::stressValue(rng, 0));
    raw[4*m] = input_detail::pack((1u << (2*shift))/4);
}

inline void fillTaps(std::uint64_t* taps, unsigned count, unsigned seed) {
    if (!count || count > 58) throw std::invalid_argument("invalid reciprocal tap count");
    std::mt19937_64 rng((std::uint64_t(2) << 32) + seed);
    const auto mask = input_detail::radix-1;
    std::uint64_t rest = 0;
    for (unsigned i = 1; i < count; ++i) {
        taps[i] = rng() & mask;
        if (i+1 == count) {
            // Full-width line: 2^2077 <= u < 6*2^2075. Its high bits are 10.
            if (count == 58) taps[i] = (1u << 25) | (taps[i] & ((1u << 24)-1));
            else taps[i] |= input_detail::radix/2;
        }
        rest += 4*taps[i];  // (2^36)^i = 4 mod 6 for i >= 1.
    }
    do {
        taps[0] = rng() & mask;
        if (count == 1) taps[0] |= input_detail::radix/2;
    } while ((rest+taps[0]) % 6 != 3);
}

}  // namespace reciprocal
