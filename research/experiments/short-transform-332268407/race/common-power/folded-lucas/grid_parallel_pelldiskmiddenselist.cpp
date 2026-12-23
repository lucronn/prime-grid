// Evaluate an affine family of monic quintics over FLINT's GF(2^24).
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <vector>

#if defined(__aarch64__) && defined(__ARM_FEATURE_CRYPTO)
#include <arm_neon.h>
#endif

using Word = std::uint32_t;
using Wide = std::uint64_t;
using Short = std::uint16_t;

namespace {
constexpr Word size = 1u << 24;
constexpr Word modulus = 0x101e6a9;
constexpr Word block = 512;

// The high three bytes of an unreduced product contribute linearly.
struct Field {
    Word correction[3][256]{};

    Field() {
        for (int i = 0; i < 3; ++i) {
            for (int j = 1; j < 256; ++j) {
                Wide value = Wide(j) << (24 + 8 * i);
                for (int bit = 47; bit >= 24; --bit) {
                    if (value >> bit & 1) value ^= Wide(modulus) << (bit - 24);
                }
                correction[i][j] = value;
            }
        }
    }

    Word mul(Word a, Word b) const {
#if defined(__aarch64__) && defined(__ARM_FEATURE_CRYPTO)
        const auto product = vreinterpretq_u64_p128(vmull_p64(a, b));
        const Wide value = vgetq_lane_u64(product, 0);
#else
        Wide value = 0;
        while (a) {
            value ^= Wide(b) << __builtin_ctz(a);
            a &= a - 1;
        }
#endif
        return (value & (size - 1)) ^ correction[0][value >> 24 & 255] ^
               correction[1][value >> 32 & 255] ^ correction[2][value >> 40];
    }

    Word inverse(Word x) const {
        assert(x);
        Word y = x;
        for (int i = 1; i < 23; ++i) y = mul(mul(y, y), x);
        return mul(y, y);
    }
};

template<class Visitor>
void classify(const Word* tags, Word length, const Word* family, Visitor visit) {
    const Field field;
    const auto mul = [&field](Word x, Word y) { return field.mul(x, y); };
    const Word a = family[0], b = family[1], d = family[2];
    const Word D = family[3], B = family[4];
    const Word Db = mul(D, b), DD = mul(D, D);
    std::array<Word, block> numerator, denominator, prefix;

    for (Word start = 0; start < length; start += block) {
        const Word count = std::min(block, length - start);
        Word product = 1;
        for (Word i = 0; i < count; ++i) {
            const Word x = tags[start + i];
            const Word square = mul(x, x);
            const Word common = mul(D, square) ^ B;
            numerator[i] = mul(x ^ a, mul(square ^ b, square) ^ d) ^ common ^ Db;
            denominator[i] = mul(x ^ a, common) ^ DD;
            prefix[i] = product;
            if (denominator[i]) product = mul(product, denominator[i]);
        }
        // One reciprocal per block by splitting off factors in reverse order.
        Word reciprocal = field.inverse(product);
        for (Word i = count; i-- > 0;) {
            if (!denominator[i]) continue;
            const Word inverse = mul(prefix[i], reciprocal);
            visit(start + i, mul(numerator[i], inverse));
            reciprocal = mul(reciprocal, denominator[i]);
        }
        assert(reciprocal == 1);
    }
}
} // namespace

// Low three bits store the count, upper thirteen store the XOR. Return
// (locator parameter, label index) pairs for every successful bucket.
extern "C" int locate(const Word* tags, const Short* checks, Word length,
                      const Word* family, Word target, Wide* output, Word* total) {
    {
        std::vector<Wide> seen(size / 64);
        for (Word i = 0; i < length; ++i) {
            const Word x = tags[i];
            if (!x || x >= size || checks[i] >= (1u << 13)) return -1;
            const Wide bit = Wide(1) << (x % 64);
            if (seen[x / 64] & bit) return -1;
            seen[x / 64] |= bit;
        }
    }
    *total = 0;
    if (!family[3] && !family[4]) return 0;

    const Word wanted = (target << 3) | 5;
    Word matches = 0;
    std::vector<Short> bins(size);
    classify(tags, length, family, [&](Word i, Word parameter) {
        auto& bin = bins[parameter];
        assert((bin & 7) < 5);
        bin = (bin + 1) ^ (checks[i] << 3);
        *total += (bin & 7) == 5;
        matches += bin == wanted;
    });
    if (!matches) return 0;
    Word written = 0;
    classify(tags, length, family, [&](Word i, Word parameter) {
        if (bins[parameter] == wanted) output[written++] = (Wide(parameter) << 32) | i;
    });
    assert(written == 5 * matches);
    return written;
}
