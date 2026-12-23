#pragma once

#include "grid_gold_transform.hpp"

namespace shifted_digits {
using Carry = std::int64_t;

// floor((2^67-1)/b), formed by two word divisions once per square.
inline Word reciprocal(Word b) {
    const Word all = ~Word(0);
    return (all/b)*8 + ((all%b)*8+7)/b;
}

// Return the upper signed word of a signed-by-unsigned product.
inline Carry estimate(Carry x, Word scale) {
    Word high = Word((__uint128_t(Word(x))*scale) >> 64);
    return Carry(high - (x < 0 ? scale : 0));
}

inline Carry reduce(Wide value, Digit base, unsigned extra, Word scale, Digit& digit) {
    const Digit width = base << extra;
    // Round (value + width/2) to a multiple of 8 or 16 before multiplying.
    const Wide offset = (base/2+4) << extra;
    const Carry x = Carry((value+offset) >> 3) >> extra;
    const Carry quotient = estimate(x, scale);
    // The quotient error is at most one. Only the low word of the residual
    // matters. At a positive exact half keep the positive remainder.
    const Digit residual = Digit(Word(value) - Word(quotient)*Word(width));
    const Digit shifted = residual + width/2 - (value > 0);
    const Digit correction = (shifted >= width) - (shifted < 0);
    digit = residual - correction*width;
    return quotient + correction;
}
}

// The input is the inverse transform, normalized and in [0,prime).
// The same radix, shift, parity and bounds as radix64_square apply.
static inline int carry_shifted(const Word* values, const Byte* parity, std::size_t n,
                                Digit base, std::size_t s, Digit multiplier, Digit* state) {
    using namespace shifted_digits;
    const Word scale = reciprocal(base);
    const Wide correction = Wide(prime)*multiplier;
    auto coefficient = [&](std::size_t i, int& count) {
        const Word residue = values[i];
        const Word bit = (i & 1) ? 0 : parity[i/2];
        const bool negative = (residue & 1) != bit;
        count += negative != (residue > prime/2);
        return Wide(residue)*multiplier - (negative ? correction : 0);
    };
    // Start four equal strips at zero. Since 4 divides s, corresponding
    // positions use the same width. The prior strips supply true carries below.
    constexpr unsigned lanes = 4;
    const std::size_t stride = n/lanes;
    Carry ends[lanes] = {};
    int lifted = 0;
    for (std::size_t i = 0; i < stride; ++i) {
        const unsigned extra = ((0-i*s) & (n-1)) < s;
        for (unsigned j = 0; j < lanes; ++j) {
            const std::size_t pos = i+j*stride;
            const Wide value = coefficient(pos, lifted);
            ends[j] = reduce(value+ends[j], base, extra, scale, state[pos]);
        }
    }
    // Re-evaluate each prefix until the two carries agree. On a tie that
    // persists to the end of a strip, retain the recomputed outgoing carry.
    Carry carry = ends[0];
    for (unsigned j = 1; j < lanes; ++j) {
        Carry guessed = 0;
        for (std::size_t i = 0; i < stride && guessed != carry; ++i) {
            const std::size_t pos = i+j*stride;
            const unsigned extra = ((0-i*s) & (n-1)) < s;
            int ignored = 0;
            Digit digit;
            const Wide value = coefficient(pos, ignored);
            guessed = reduce(value+guessed, base, extra, scale, digit);
            carry = reduce(value+carry, base, extra, scale, state[pos]);
        }
        if (guessed == carry) carry = ends[j];
    }
    while (carry < -3 || carry > 3) {
        carry = -carry;
        for (std::size_t i = 0; carry && i < n; ++i) {
            const unsigned extra = ((0-i*s) & (n-1)) < s;
            carry = reduce(carry+state[i], base, extra, scale, state[i]);
        }
    }
    state[0] -= Digit(carry);
    return lifted;
}
