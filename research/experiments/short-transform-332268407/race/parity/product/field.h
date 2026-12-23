#pragma once
#include <gmpxx.h>
#include <numeric>

namespace product {
constexpr u64 q = 4294967279ULL;
constexpr u64 root = 3290487356ULL;
constexpr u32 length = 1u << 23;
constexpr u32 width = 512;
constexpr u32 height = length / (2 * width);

constexpr u64 power(u64 base, unsigned n) {
    u64 value = 1;
    while (n) {
        if (n & 1) value = value * base % q;
        base = base * base % q;
        n >>= 1;
    }
    return value;
}
static_assert(power(root, length) == 2);

// With r_i = -p*i mod N and t^N = 2, w_i = t^r_i. Then
// w_i*w_j = w_(i+j mod N) * 2^((r_i+r_j-r_(i+j mod N))/N).
// The input dot products therefore multiply to the raw output dot product.
Words weights() {
    constexpr u32 step = exponent % length;
    constexpr u64 onWrap = power(root, length - step);
    constexpr u64 regular = onWrap * ((q + 1) / 2) % q;
    Words values(length);
    u32 r = 0;
    u64 w = 1;
    for (u32 i = 0; i < length; ++i) {
        u32 col = i / (2 * height);
        u32 row = i / 2 % height;
        values[2 * (row * width + col) + (i & 1)] = u32(w);
        w = w * (r < step ? onWrap : regular) % q;
        r = (r - step) & (length - 1);
    }
    if (w != 1 || r) throw std::runtime_error("incomplete weight cycle");
    return values;
}

u64 sum(const Buffer<u32>& partial) {
    auto terms = partial.read();
    return std::accumulate(terms.begin(), terms.end(), u64{0}) % q;
}

mpz_class integer(const Words& words) {
    validate(words);
    mpz_class value;
    mpz_import(value.get_mpz_t(), words.size(), -1, sizeof(u32), 0, 0, words.data());
    return value;
}

// For two canonical operands the product is below (2^p-1)^2.
// A single Mersenne fold and at most one subtraction suffice.
Words exact(const Words& a, const Words& b) {
    mpz_class value = integer(a) * integer(b);
    mpz_class high = value >> exponent;
    mpz_fdiv_r_2exp(value.get_mpz_t(), value.get_mpz_t(), exponent);
    value += high;
    mpz_class modulus = (mpz_class(1) << exponent) - 1;
    if (value >= modulus) value -= modulus;
    if (value <= 0 || value >= modulus) throw std::runtime_error("invalid product");
    Words result(wordCount);
    mpz_export(result.data(), nullptr, -1, sizeof(u32), 0, 0, value.get_mpz_t());
    validate(result);
    return result;
}
} // namespace product
