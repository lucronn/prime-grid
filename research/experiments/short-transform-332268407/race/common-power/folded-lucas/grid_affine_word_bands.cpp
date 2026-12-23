// Trial division for n = 1 + b^(2^24) 2^(16k), grouped by v2(k).
#include <algorithm>
#include <array>
#include <cstdint>
#include "grid_affine_word_residues.hpp"

using grid::Double;
using grid::Residues;
using grid::Word;
using Index = std::uint32_t;

namespace {
constexpr unsigned rows = 81;
constexpr unsigned buckets = 1 << 14;
constexpr unsigned mask = buckets-1;

struct RowIndex {
    std::array<unsigned char, buckets> head{};
    std::array<unsigned char, rows> next;
    std::array<Word, rows> key;

    void build(const Index* bases, const Residues& mod) {
        for (unsigned i = 0; i < rows; ++i) {
            Word value = mod.multiply(bases[i], mod.scale);
            for (int j = 0; j < 24; ++j) value = mod.multiply(value, value);
            key[i] = value;
            next[i] = head[value & mask];
            head[value & mask] = i+1;
        }
    }

    void clear() {
        for (Word value : key) head[value & mask] = 0;
    }

    void exclude(Word target, Word i, Word period, Word columns, Index trial,
                 Index* factors) const {
        for (unsigned node = head[target & mask]; node; node = next[node-1]) {
            if (key[node-1] != target) continue;
            Index* row = factors+(node-1)*columns;
            for (Word pos = i; pos < columns; pos += period) {
                if (!row[pos]) row[pos] = trial;
            }
        }
    }
};

Word direct_power(Word base, Word exponent, Word p) {
    Word result = 1;
    while (exponent) {
        if (exponent & 1) result = Double(result)*base % p;
        base = Double(base)*base % p;
        exponent >>= 1;
    }
    return result;
}
}

// Each nonzero output records the first trial divisor as (p-1)/2^(g+6).
// Only the positions k=2^g (2i+1) are present in this compact strip.
extern "C" int strike_band(const Index* bases, unsigned g, const Word* primes,
                           Word length, Index* factors, Word* stats) {
    if (g < 1 || g > 19) return -1;
    const Word columns = std::max(1u, (1u << 18) >> g);
    const Word stride = Word(1) << (g+6);
    RowIndex index;
    for (Word t = 0; t < length; ++t) {
        const Word p = primes[t];
        if (p <= (1u << 23) || p >= (Word(1) << 46) || (p-1)%stride != 0 ||
            ((p-1)/stride) > UINT32_MAX) return -2;
        const Word odd = (p-1) >> __builtin_ctzll(p-1);
        const Word c = std::max(odd, (p-1) >> 24);
        const Residues mod(p);
        Word inverse = mod.multiply((p+1)/2, mod.scale);
        for (unsigned j = 0; j < g+4; ++j) inverse = mod.multiply(inverse, inverse);
        Word target = p-inverse;
        if (mod.power(target, c) != mod.one) continue;

        const Word step = mod.multiply(target, target);
        const Word period = std::min((p-1)/stride, c%2 ? c : c/2);
        const Word limit = std::min(columns, period);
        ++stats[0];
        stats[1] += limit;
        index.build(bases, mod);
        const Index trial = Index((p-1)/stride);
        Word i = 0;
        if (limit >= 64) {
            // Four interleaved column progressions hide the latency of a modular product.
            std::array<Word, 4> lanes;
            for (Word& x : lanes) {
                x = target;
                target = mod.multiply(target, step);
            }
            const Word twice = mod.multiply(step, step);
            const Word jump = mod.multiply(twice, twice);
            for (; i+4 <= limit; i += 4) {
                for (unsigned j = 0; j < lanes.size(); ++j) {
                    index.exclude(lanes[j], i+j, period, columns, trial, factors);
                }
                for (Word& x : lanes) x = mod.multiply(x, jump);
            }
            target = lanes[0];
        }
        for (; i < limit; ++i) {
            index.exclude(target, i, period, columns, trial, factors);
            target = mod.multiply(target, step);
        }
        index.clear();
    }
    return 0;
}

// Verify every recorded divisor with ordinary division, without periods,
// subgroup filters, hash tables or Montgomery representation.
extern "C" int verify_band(const Index* bases, unsigned g, const Index* factors) {
    if (g < 1 || g > 19) return -1;
    const Word columns = std::max(1u, (1u << 18) >> g);
    for (unsigned r = 0; r < rows; ++r) {
        for (Word i = 0; i < columns; ++i) {
            const Word v = factors[r*columns+i];
            if (!v) continue;
            const Word p = 1+(v << (g+6));
            const Word k = (2*i+1) << g;
            const Word a = direct_power(bases[r], 1u << 24, p);
            const Word b = direct_power(2, 16*k, p);
            if ((Double(a)*b+1)%p != 0) return -2;
        }
    }
    return 0;
}
