#pragma once

// 10M two-field trial at p = 389151821, 1024 columns and 5120 lines.
// Each plane holds two packed u32s per thread. A warp reads adjacent
// words, even though the thread's eight physical columns have stride 128.
namespace table_native {
#if defined(__CUDACC__) || defined(__CUDA__)
#define TABLE_INLINE __device__ __forceinline__
#else
#define TABLE_INLINE inline
#endif

using Signed = long long;
using Unsigned = unsigned long long;
struct Split { Signed digit, carry; };

TABLE_INLINE unsigned threshold(const unsigned* table, unsigned x, unsigned line, bool high) {
    const unsigned word = unsigned(high)*(10u << 17) + line*256 + (x >> 9)*128 + (x & 127);
    const unsigned shiftBits = ((x >> 7) & 3)*8;
    return (table[word] >> shiftBits) & 255;
}

TABLE_INLINE unsigned previousX(unsigned x, unsigned line) {
    return (x - ((line & 1023) == 0)) & 1023;
}

TABLE_INLINE unsigned previousLine(unsigned line) {
    return line ? line-1 : 5119;
}

// At an entrance the predecessor shift can be -1. The same signed
// extraction is exact at the final low split, where |y| < 2^56.
TABLE_INLINE int shift(Signed y, bool big, unsigned t) {
    const int top = int(y >> (28 + big));
    return (top + int(2*t+1)) >> 9;
}

TABLE_INLINE Signed recode(Signed y, bool big, int own, int incoming) {
    return y - own*(1ll << (37 + big)) + incoming;
}

TABLE_INLINE Split splitLow(Signed value, bool big, unsigned t) {
    const int carry = shift(value, big, t);
    return {recode(value, big, carry, 0), carry};
}

// bottom = X mod 2^64, top = floor(X / 2^32), with 32 overlapping bits.
// The nine leading remainder bits round up at 511-2*t. Subtract the
// multiple modulo 2^64 since the signed result fits in 39 bits.
TABLE_INLINE Split split(Unsigned bottom, Signed top, bool big, unsigned t) {
    const unsigned bits = 5 + big;
    const unsigned fraction = unsigned(bottom >> (bits+23)) & 511;
    const unsigned up = fraction > 510u-2*t;
    const Signed carry = (top >> bits) + up;
    return {Signed(bottom - (Unsigned(carry) << (37+big))), carry};
}

#undef TABLE_INLINE
} // namespace table_native
