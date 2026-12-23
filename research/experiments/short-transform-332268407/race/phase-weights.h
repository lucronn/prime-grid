#pragma once

#include "marin/arith.h"

// Write (-p*j) mod 2^24 as lo + 4096*hi before exponentiation.
// The low table is permuted by -p so adjacent digits read adjacent pairs.
// Both halves are exact, including at the cyclic boundary.
constexpr uint32 phase_exponent = 332268407;
constexpr uint32 phase_size = 4096;
constexpr size_t phase_words = 4 * phase_size;

inline uint64 phase_weight(const uint64* pairs, size_t j, bool inverse) {
    const uint32 phase = (0u - phase_exponent) * uint32(j);
    const size_t a = j % phase_size;
    const size_t b = phase_size + (phase / phase_size) % phase_size;
    return mod_mul(pairs[2 * a + inverse], pairs[2 * b + inverse]);
}

inline void scaled_weights(size_t n, uint32 exponent, uint64* pairs, uint8* widths) {
    if (n != phase_size * phase_size || exponent != phase_exponent)
        throw std::invalid_argument("unsupported phase table");
    const uint64 root = mod_pow(554, (MOD_P - 1) / 192 / n);
    const uint64 scale = mod_invert(n / 2);
    for (uint32 j = 0; j < phase_size; ++j) {
        const uint32 lo = (0u - phase_exponent) * j % phase_size;
        const uint64 f = mod_pow(root, lo);
        const uint64 g = mod_mul(scale, mod_pow(root, j * phase_size));
        pairs[2 * j] = f;
        pairs[2 * j + 1] = mod_invert(f);
        pairs[2 * (phase_size + j)] = g;
        pairs[2 * (phase_size + j) + 1] = mod_invert(g);
    }
    for (uint32 j = 0; j < n; ++j) {
        const uint32 phase = ((0u - exponent) * j) % n;
        widths[j] = uint8(exponent / n + (phase < exponent % n));
    }
}
