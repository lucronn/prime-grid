#pragma once

// Exact radix-two transforms over the Goldilocks prime.
#include <cstddef>
#include <cstdint>
#include <new>
#include <vector>

using Word = std::uint64_t;
using Byte = std::uint8_t;
using Array = std::vector<Word>;
using Wide = __int128_t;
using Digit = std::int32_t;

static inline Wide balance(Wide value, Digit base, Digit& digit) {
    Wide quotient = value / base;
    Digit remainder = Digit(value - quotient*base);
    if (remainder > base/2) {
        remainder -= base;
        ++quotient;
    } else if (remainder < -base/2) {
        remainder += base;
        --quotient;
    }
    digit = remainder;
    return quotient;
}

constexpr Word prime = 0xffffffff00000001ULL;
constexpr Word epsilon = (Word(1) << 32) - 1;
constexpr Word radix = 1 << 20;

static Word add(Word a, Word b) {
    return a + b + (a >= prime-b ? epsilon : 0);
}

static Word subtract(Word a, Word b) {
    return a - b - (a < b ? epsilon : 0);
}

static Word multiply(Word a, Word b) {
    // 2^64 = 2^32-1 and 2^96 = -1 in the field.
    __uint128_t product = __uint128_t(a)*b;
    Word high = Word(product >> 64);
    Word low = Word(product);
    if (low >= prime) low -= prime;
    return add(subtract(low, high >> 32), (high & epsilon)*epsilon);
}

static Word power(Word a, Word exponent) {
    Word result = 1;
    while (exponent) {
        if (exponent & 1) result = multiply(result, a);
        a = multiply(a, a);
        exponent >>= 1;
    }
    return result;
}

// Forward decimation in frequency, inverse decimation in time.
// All spectra use the same bit-reversed order.
static void transform(Array& values, Word root, bool inverse) {
    std::size_t size = values.size();
    for (std::size_t stage = 1; stage < size; stage *= 2) {
        std::size_t half = inverse ? stage : size/(2*stage);
        Word step = power(root, size/(2*half));
        for (std::size_t base = 0; base < size; base += 2*half) {
            Word weight = 1;
            for (std::size_t i = base; i < base+half; ++i) {
                Word x = values[i], y = values[i+half];
                if (inverse) y = multiply(y, weight);
                values[i] = add(x, y);
                Word difference = subtract(x, y);
                values[i+half] = inverse ? difference : multiply(difference, weight);
                weight = multiply(weight, step);
            }
        }
    }
}
