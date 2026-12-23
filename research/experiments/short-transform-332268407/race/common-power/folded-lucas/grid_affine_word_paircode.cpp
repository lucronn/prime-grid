// A product of 24 binary choices gives two lists of 4096 residues per trial.
#include <array>
#include <cstdint>
#include <vector>
#include "grid_affine_word_residues.hpp"

namespace {
using grid::Word;
using grid::Double;
using grid::Residues;
constexpr unsigned half = 12;
constexpr unsigned side = 1u << half;
constexpr unsigned buckets = 2*side;
using List = std::array<Word, side>;
using Index = std::uint16_t;

void expand(List& values, Word root, const Word* ratios, const Residues& mod) {
    values[0] = root;
    for (unsigned i = 0; i < half; ++i) {
        unsigned offset = 1u << i;
        for (unsigned j = 0; j < offset; ++j)
            values[offset+j] = mod.multiply(values[j], ratios[i]);
    }
}

unsigned bucket(Word x) {
    return (x*11400714819323198485ULL) >> (64-half-1);
}

// Count ordered equal-value pairs, including each entry paired with itself.
unsigned coincidences(const List& values) {
    std::array<Index, buckets> counts{};
    std::array<Word, buckets> keys;
    unsigned total = 0;
    for (Word value : values) {
        unsigned slot = bucket(value);
        while (counts[slot] && keys[slot] != value)
            slot = (slot+1) % buckets;
        keys[slot] = value;
        total += 2*counts[slot]+1;
        ++counts[slot];
    }
    return total;
}
}

// The two normalized histograms convolve to the distribution for a random label.
extern "C" int arm_collisions(const Word* pairs, Word degree, const Word* primes,
                              unsigned length, unsigned* result) {
    if (!degree || (degree & (degree-1))) return -1;
    for (unsigned trial = 0; trial < length; ++trial) {
        const Word p = primes[trial];
        if (p < 3 || p >= (Word(1)<<46) || (p-1)%(2*degree)) return -2;
        const Residues mod(p);
        for (unsigned arm = 0; arm < 2; ++arm) {
            std::array<Word, half> ratios;
            for (unsigned i = 0; i < half; ++i) {
                const unsigned offset = 2*(arm*half+i);
                const Word a = mod.multiply(pairs[offset]%p, mod.scale);
                const Word b = mod.multiply(pairs[offset+1]%p, mod.scale);
                if (!a || !b) return -3;
                ratios[i] = mod.power(mod.multiply(b, mod.power(a, p-2)), degree);
            }
            List values;
            expand(values, mod.one, ratios.data(), mod);
            result[2*trial+arm] = coincidences(values);
        }
    }
    return 0;
}

// Store a one-based index of the first divisor so an independent pass can verify it.
extern "C" int strike(const Word* pairs, unsigned k, Word degree,
                      const Word* primes, unsigned length, Index* first) {
    if (length > UINT16_MAX || !degree || (degree & (degree-1))) return -1;
    for (unsigned trial = 0; trial < length; ++trial) {
        const Word p = primes[trial];
        if (p < 3 || p >= (Word(1)<<46) || (p-1)%(2*degree)) return -2;
        const Residues mod(p);
        Word base = mod.power(mod.multiply(2, mod.scale), k);
        std::array<Word, 2*half> ratios;
        for (unsigned i = 0; i < 2*half; ++i) {
            Word a = mod.multiply(pairs[2*i]%p, mod.scale);
            Word b = mod.multiply(pairs[2*i+1]%p, mod.scale);
            if (!a || !b) return -3;
            base = mod.multiply(base, a);
            // Put the upper twelve choices on the other side of the equation.
            const Word quotient = i < half ? mod.multiply(b, mod.power(a, p-2))
                                           : mod.multiply(a, mod.power(b, p-2));
            ratios[i] = mod.power(quotient, degree);
        }
        List left, right;
        expand(left, mod.power(base, degree), ratios.data(), mod);
        expand(right, p-mod.one, ratios.data()+half, mod);
        std::array<Index, buckets> head{};
        std::array<Index, side> next;
        for (unsigned j = 0; j < side; ++j) {
            auto& top = head[bucket(right[j])];
            next[j] = top;
            top = j+1;
        }
        for (unsigned i = 0; i < side; ++i) {
            for (Index pos = head[bucket(left[i])]; pos; pos = next[pos-1]) {
                if (right[pos-1] == left[i]) {
                    auto& divisor = first[(pos-1)*side+i];
                    if (!divisor) divisor = trial+1;
                }
            }
        }
    }
    return 0;
}

// Direct evaluation of every rejected number. No inverses, tables or ratios.
extern "C" int verify(const Word* pairs, unsigned k, Word degree,
                      const Word* primes, unsigned length, const Index* first) {
    std::vector<Word> scales(length, 1);
    for (unsigned trial = 0; trial < length; ++trial) {
        const Word p = primes[trial];
        Word two = 2;
        for (unsigned e = k; e; e >>= 1) {
            if (e&1) scales[trial] = Double(scales[trial])*two % p;
            two = Double(two)*two % p;
        }
    }
    for (unsigned index = 0; index < side*side; ++index) {
        if (!first[index]) continue;
        if (first[index] > length) return -1;
        const Word p = primes[first[index]-1];
        Word x = scales[first[index]-1];
        for (unsigned i = 0; i < 2*half; ++i)
            x = Double(x)*pairs[2*i+((index>>i)&1)] % p;
        for (Word power = 1; power < degree; power <<= 1)
            x = Double(x)*x % p;
        if (x != p-1) return -2;
    }
    return 0;
}
