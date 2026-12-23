#pragma once

// Each prefix fixes the low bits of the frequency in bit-reversed order.
// Twist the next 16 input points to account for those bits.
constexpr size_t middle_words = 2 * (64 + 1024) * 16;
inline void middle_roots(uint64* table) {
    size_t start = 0;
    for (size_t size : {64, 1024}) {
        const uint64 root = mod_root_nth(16 * size);
        for (size_t i = 0; i < size; ++i) {
            const uint64 w = mod_pow(root, ibdwt::bitrev(i, size));
            const uint64 wi = mod_invert(w);
            uint64 f = 1, b = 1;
            for (size_t j = 0; j < 16; ++j) {
                const size_t pos = start + i * 16 + j;
                table[pos] = f;
                table[middle_words / 2 + pos] = b;
                f = mod_mul(f, w);
                b = mod_mul(b, wi);
            }
        }
        start += 16 * size;
    }
}
