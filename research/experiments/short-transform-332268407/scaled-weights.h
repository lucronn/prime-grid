#pragma once

#include "marin/arith.h"

// The flat Marin square and product return (n/2) times the convolution.
// Store digits at scale s = 2/n. Then (n/2)*s*s = s, so the same inverse
// weight decodes a product, an ordinary upload, and the second carry pass.
inline void scaled_weights(size_t n, uint32 exponent, uint64* weights, uint8* widths) {
    if (n != (1u << 24) || exponent != 332268407)
        throw std::invalid_argument("unsupported signed transform");
    const uint64 root = mod_pow(554, (MOD_P - 1) / 192 / n);
    const uint64 remainder = exponent % n;
    const uint64 narrow_inverse = mod_pow(root, remainder);
    const uint64 narrow = mod_invert(narrow_inverse);
    // Each step changes the exponent of root by -remainder, plus n if
    // the digit is wide. Since root^n = 2, only two ratios are needed.
    const uint64 forward[] = {narrow, mod_add(narrow, narrow)};
    const uint64 backward[] = {narrow_inverse, mod_half(narrow_inverse)};
    const uint64 scale = mod_invert(n / 2);
    uint64 weight = scale, inverse = n / 2;
    uint64 phase = 0;
    for (size_t j = 0; j < n; ++j) {
        const size_t slot = (j % 4) * (n / 4) + j / 4;
        weights[2 * slot] = weight;
        weights[2 * slot + 1] = inverse;
        const bool wide = phase < remainder;
        widths[j] = uint8(exponent / n + wide);
        phase = (phase + n - remainder) % n;
        weight = mod_mul(weight, forward[wide]);
        inverse = mod_mul(inverse, backward[wide]);
    }
    if (phase != 0 || weight != scale || inverse != n / 2)
        throw std::logic_error("weight cycle failed to close");
}
