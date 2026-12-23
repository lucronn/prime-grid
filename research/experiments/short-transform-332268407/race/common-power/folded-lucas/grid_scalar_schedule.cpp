// Bit-packed accelerators for the scalar locator. No candidate numbers are tested here.
#include <algorithm>
#include <cstdint>
#include <vector>

using Word = std::uint64_t;
using Label = std::uint32_t;

// Multiply by R(z^stride) by XORing a shifted copy for each of its exponents.
static void multiply(Word *out, const Word *in, int words, int stride) {
    std::copy_n(in, words, out);
    for (int a = 2; ; ++a) {
        int shift = (a * a / 3) * stride;
        if (shift >= 64 * words) break;
        if (a % 3 == 0) continue;
        int pos = shift / 64, bit = shift % 64;
        if (bit) {
            out[pos] ^= in[0] << bit;
            for (int i = 1; i < words - pos; ++i) {
                out[pos + i] ^= (in[i] << bit) | (in[i - 1] >> (64 - bit));
            }
        } else {
            for (int i = 0; i < words - pos; ++i) out[pos + i] ^= in[i];
        }
    }
}

extern "C" void power(Word *out, int words, int exponent) {
    std::vector<Word> tmp(words);
    std::fill_n(out, words, 0);
    out[0] = 1;
    for (int stride = 1; stride <= exponent; stride *= 2) {
        if (!(stride & exponent)) continue;
        multiply(tmp.data(), out, words, stride);
        std::copy_n(tmp.data(), words, out);
    }
}

// One row of the mixing table for each (phase, age), with the order of
// delays reversed. The dot product is over F_2, exactly as in mixed().
extern "C" void encode(const Label *labels, Label *keys, int count,
                       int block, int period, int height, int first, int last,
                       const Word *planes, const Word *masks) {
    int words = height / 64;
    for (int i = 0; i < count; ++i) {
        int birth = labels[i] / block;
        const Word *plane = planes + (labels[i] % block) * words;
        Label key = 0;
        for (int p = std::max(first, birth); p <= last; ++p) {
            int age = p - birth;
            const Word *mask = masks + ((p % period) * height + age) * words;
            Word parity = 0;
            for (int j = 0; j <= age / 64; ++j) parity ^= plane[j] & mask[j];
            key |= Label(__builtin_parityll(parity)) << (p - first);
        }
        keys[i] = key;
    }
}
