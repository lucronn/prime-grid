// Screen 32 powers of four at a time for 2^30 < q < 2^32/3, q coprime to 6.
#include <cstddef>
#include <cstdint>

using Word = uint64_t;
constexpr Word limit = (Word(3) << 24) - 1;

// Write -Y mod q as 2s mod q with 2s = 2 mod 6 and 0 <= s < 3q.
static Word lift(Word r, Word q) {
    Word k = ((8 - r % 6) * (q % 6)) % 6;
    return (r + k * q) >> 1;
}

// Obtain 32 binary digits at a time, carrying the exact remainder.
static Word digits(Word &s, Word modulus) {
    Word numerator = s << 32;
    Word block = numerator / modulus;
    s = numerator - block * modulus;
    return block;
}

static uint32_t matches(Word bits, Word modulus) {
    // Find 1000000 starting at each of the 16 even offsets in the first half.
    Word pairs = (bits << 1) | (bits << 2);
    Word occupied = pairs | (pairs << 2) | (pairs << 4);
    Word starts = bits & ~occupied & UINT64_C(0xaaaaaaaa00000000);
    uint32_t found = 0;
    while (starts) {
        unsigned pos = __builtin_clzll(starts);
        Word prefix = (bits << pos) >> 32;
        Word s = (prefix * modulus + UINT32_MAX) >> 32;
        if (2 * s - modulus <= limit) found |= 1u << (pos / 2);
        starts ^= (Word(1) << 63) >> pos;
    }
    return found;
}

extern "C" void windows(const Word *primes, const Word *residues, size_t count, uint32_t *out) {
    for (size_t i = 0; i < count; ++i) {
        Word q = primes[i];
        Word modulus = 3 * q;
        Word s = lift(q - residues[i], q);
        Word hi = digits(s, modulus);
        Word mid = digits(s, modulus);
        Word lo = digits(s, modulus);
        out[i] = matches((hi << 32) | mid, modulus)
               | (matches((mid << 32) | lo, modulus) << 16);
    }
}

// Same inputs and output, direct scalar recurrence after the common reduction.
extern "C" void scalar(const Word *primes, const Word *residues, size_t count, uint32_t *out) {
    for (size_t i = 0; i < count; ++i) {
        Word q = primes[i];
        Word modulus = 3 * q;
        Word s = lift(q - residues[i], q);
        uint32_t found = 0;
        for (unsigned t = 0; t < 32; ++t) {
            if (2 * s - modulus <= limit) found |= 1u << t;
            s *= 4;
            if (s >= 2 * modulus) s -= 2 * modulus;
            if (s >= modulus) s -= modulus;
        }
        out[i] = found;
    }
}
