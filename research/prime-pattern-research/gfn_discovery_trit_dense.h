#pragma once

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

namespace trit_dense {
namespace detail {
constexpr int length = 1 << 21;

inline int32_t residue(int64_t value, int32_t q) {
    const int32_t r = int32_t(value % q);
    return r < 0 ? r + q : r;
}

inline int32_t power(int32_t x, int32_t exponent, int32_t q) {
    int32_t value = 1;
    for (; exponent; exponent >>= 1) {
        if (exponent & 1) value = residue(int64_t(value) * x, q);
        x = residue(int64_t(x) * x, q);
    }
    return value;
}

inline uint32_t draw(uint32_t& state) {
    state ^= state << 13;
    state ^= state >> 17;
    state ^= state << 5;
    return state;
}

inline int32_t ratio(uint32_t seed, int32_t q) {
    uint32_t state = seed ^ 0xb19374adu;
    int32_t x = 2 + int32_t(draw(state) % uint32_t(q - 3));
    // Every field in this bank has an odd divisor > 1 of q-1.
    for (;;) {
        const int32_t end = power(x, length, q);
        if (end != 1 && end != q - 1) return x;
        x = x == q - 2 ? 2 : x + 1;
    }
}

inline int64_t triangle(int64_t k) {
    return (k + 1) * (k + 2) / 2;
}

// The three counts at total degrees i, i+n and i+2n are quadratic in i.
// The last two terms at i=n-2,n-1 have zero third count automatically.
inline int32_t coefficient(int i, int n, int32_t end, int32_t q) {
    const int64_t a = triangle(i);
    const int64_t b = triangle(i + n);
    const int64_t c = triangle(i + 2 * n);
    const int32_t once = residue(b - 3 * a, q);
    const int32_t twice = residue(c - 3 * b + 3 * a, q);
    const int32_t wrap = residue(int64_t(end) * twice - once, q);
    return residue(a + int64_t(end) * wrap, q);
}

inline int32_t add(int32_t a, int32_t b, int32_t q) {
    const uint32_t sum = uint32_t(a) + uint32_t(b);
    return int32_t(sum >= uint32_t(q) ? sum - uint32_t(q) : sum);
}
}  // namespace detail

inline void fill(int32_t* x, int kind, int32_t q, int32_t previous, int32_t part, uint32_t seed) {
    const int32_t lambda = detail::ratio(seed, q);
    const int32_t scale = kind == 0 ? detail::residue(int64_t(previous) * part, q) : 1;
    if (scale == 0) abort();
    int32_t word = detail::power(scale, q - 2, q);
    uint32_t state = (seed ^ 0x6a09e667u) | 1u;
    for (int i = 0; i < detail::length; ++i) {
        x[i] = (detail::draw(state) & 1) ? word - q : word;
        word = int32_t(uint64_t(word) * lambda % uint32_t(q));
    }
}

inline void verify(const int32_t* x, int kind, int32_t q, int32_t base,
                   int32_t s, int32_t part, uint32_t seed) {
    constexpr int n = detail::length;
    const int32_t lambda = detail::ratio(seed, q);
    const int32_t end = detail::power(lambda, n, q);
    int32_t f = detail::coefficient(0, n, end, q);
    const int32_t f1 = detail::coefficient(1, n, end, q);
    const int32_t f2 = detail::coefficient(2, n, end, q);
    int32_t delta = detail::residue(f1 - f, q);
    const int32_t second = detail::residue(int64_t(f2) - 2LL * f1 + f, q);
    const int32_t leading = detail::residue(int64_t(kind == 0 ? s : base) * part, q);
    const int32_t trailing = kind == 0 ? 0 : detail::residue(part, q);
    int32_t factor = kind == 0 ? detail::residue(int64_t(1) << 32, q) : 1;
    int64_t previous = -int64_t(x[n - 1]);
    for (int i = 0; i < n; ++i) {
        const int32_t word = x[i];
        // At q <= 1,103,626,241 the three signed products together fit 64 bits.
        const int64_t difference = int64_t(leading) * word - previous * trailing
                                 - int64_t(factor) * f;
        if (word < -q || word > q || difference % q != 0) {
            fprintf(stderr, "Cubic output mismatch kind=%d q=%d i=%d x=%d residual=%lld\n",
                    kind, q, i, word, static_cast<long long>(difference % q));
            abort();
        }
        previous = word;
        factor = int32_t(uint64_t(factor) * lambda % uint32_t(q));
        f = detail::add(f, delta, q);
        delta = detail::add(delta, second, q);
    }
}
}  // namespace trit_dense
