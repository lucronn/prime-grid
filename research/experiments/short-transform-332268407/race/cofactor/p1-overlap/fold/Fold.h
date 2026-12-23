#pragma once

#include "Pm1.h"
#include <stdexcept>

// Split the base-3 exponent into a 12-bit head followed by 113 128-bit chunks.
// S=head+sum(chunks).  Let S=(2^128-1)h+r.  The first product seed is
// 3^(head+h); combining all further prefix powers gives 3^floor(E/(2^128-1)).
struct Fold {
    static constexpr u32 length = 128;
    static constexpr u32 chunks = 113;
    static constexpr u32 prefix = 12;
    static constexpr u32 bits = prefix + length*chunks;

    u32 head;
    u32 h;
    Words remainder;

    explicit Fold(const Words& power) {
        if (pm1::bitLength(power) != bits) throw std::invalid_argument("wrong exponent size");
        head = power.at(4*chunks);
        Words sum{head};
        for (u32 j = 0; j < chunks; ++j)
            pm1::addBits(sum,power,j*length,length);
        if (sum.size() != 5 || sum[4] > chunks) throw std::runtime_error("chunk sum");
        h = sum[4];
        // Divide once by 2^128-1. Fold the high carry into the low limbs.
        using Wide = unsigned __int128;
        Wide low = 0;
        for (int i = 3; i >= 0; --i) low = (low << 32) | sum[i];
        const Wide radixMinusOne = ~Wide(0);
        if (low >= radixMinusOne-h) {
            low -= radixMinusOne-h;
            ++h;
        } else {
            low += h;
        }
        for (u32 i = 0; i < 4; ++i) {
            remainder.push_back(u32(low));
            low >>= 32;
        }
    }

    // Both initial powers fit in fewer than 7,000 bits before reduction.
    static Words seed(u32 e, u32 count) {
        Words value{1};
        for (u32 i = 0; i < e; ++i) {
            u64 carry = 0;
            for (auto& limb : value) {
                u64 v = 3*u64(limb)+carry;
                limb = u32(v);
                carry = v >> 32;
            }
            if (carry) value.push_back(u32(carry));
        }
        if (value.size() > count) throw std::invalid_argument("seed too wide");
        value.resize(count);
        return value;
    }
};
