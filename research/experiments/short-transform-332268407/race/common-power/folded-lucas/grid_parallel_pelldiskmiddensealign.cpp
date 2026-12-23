// Reduced sweeps. The same clipping and lifted roots run with or without the CRT.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>

using Word = std::uint64_t;

static Word floor_root(Word value) {
    Word root = static_cast<Word>(std::sqrt(static_cast<double>(value)));
    while ((root + 1) * (root + 1) <= value) ++root;
    while (root * root > value) --root;
    return root;
}

// The two possible classes for x modulo Q are r and -r.
static Word positive_root(Word a, unsigned q) {
    const Word Q = Word(1) << q;
    Word inverse = 1;
    for (unsigned bits = 2; bits < q; bits = 2 * bits - 1)
        inverse *= (3 - a * inverse * inverse) >> 1;
    const Word r = (a * inverse) & (Q - 1);
    assert(((r * r - a) & (2 * Q - 1)) == 0);
    return std::min(r, Q - r);
}

extern "C" Word sweep(unsigned q, Word first, Word stride, Word labels,
                      Word modulus, Word count, const std::uint32_t* classes,
                      std::uint8_t* answer, Word* hits) {
    assert(4 <= q && q < 60 && labels > 1 && first % 2);
    const Word Q = Word(1) << q;
    const Word last = first + stride * (labels - 1);
    assert(last < Q && last < (Word(1) << (62 - q)));
    const Word lower = 1 + first * Q;
    const Word upper = 1 + last * Q;
    const Word max_x = floor_root(upper / 5);
    const Word max_y = floor_root((upper - 5) / 12);
    assert(max_x < Q / 2);
    const std::int64_t left = -std::int64_t((max_y + 1) / 10);
    const std::int64_t right = (max_y - 1) / 10;
    constexpr Word inverse_five = 0xcccccccccccccccdULL;
    Word rows = 0;
    *hits = 0;
    for (Word i = 0; i < count; ++i) {
        assert(classes[i] < modulus);
        const auto offset = (std::int64_t(classes[i]) - left) % std::int64_t(modulus);
        for (auto v = left + offset; v <= right; v += std::int64_t(modulus)) {
            ++rows;
            const std::int64_t y = 1 + 10 * v;
            const Word vertical = 12 * Word(y*y);
            const Word x = positive_root(inverse_five * (1 + Q - vertical), q);
            if (x > max_x) continue;
            const Word n = 5 * x * x + vertical;
            if (n < lower || n > upper || (n - lower) % (stride * Q)) continue;
            const Word j = (n - lower) / (stride * Q);
            answer[j >> 3] ^= 1u << (j & 7);
            ++*hits;
        }
    }
    return rows;
}
