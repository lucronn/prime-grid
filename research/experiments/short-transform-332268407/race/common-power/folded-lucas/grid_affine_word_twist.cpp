// Trial-prime joins for Norm(1+i (2^54 a b)^(2^21)).
#include <algorithm>
#include <array>
#include <cstdint>
#include "grid_affine_word_residues.hpp"

namespace {
using grid::Double;
using grid::Residues;
using grid::Word;
using Index = std::uint32_t;
constexpr unsigned count = 1280;
constexpr unsigned side = 2*count;
constexpr unsigned shift = 54;
constexpr unsigned depth = 21;
constexpr Word degree = Word(1) << depth;
constexpr unsigned buckets = 8192;
using Values = std::array<Word, side>;

struct Factor {
    Index real, imag, norm;
};

// Replace each unit by scale divided by that unit, with one inversion.
void divide_all(Values& values, unsigned size, Word scale, const Residues& mod) {
    Values prefix;
    Word product = mod.one;
    for (unsigned j = 0; j < size; ++j) {
        prefix[j] = product;
        product = mod.multiply(product, values[j]);
    }
    Word inverse = mod.multiply(scale, mod.power(product, mod.p-2));
    for (unsigned j = size; j-- > 0;) {
        const Word next = mod.multiply(inverse, values[j]);
        values[j] = mod.multiply(inverse, prefix[j]);
        inverse = next;
    }
}

// Evaluate a and its conjugate at i=root, then take the common power.
void powers(const Factor* factors, Word root, Values& values, const Residues& mod) {
    const Word weighted = mod.multiply(mod.scale, root);
    for (unsigned j = 0; j < count; ++j) {
        const Word x = mod.multiply(factors[j].real, mod.scale);
        const Word y = mod.multiply(factors[j].imag, weighted);
        values[2*j] = x+y >= mod.p ? x+y-mod.p : x+y;
        values[2*j+1] = x >= y ? x-y : x+mod.p-y;
    }
    for (unsigned i = 0; i < depth; ++i) {
        for (auto& value : values) value = mod.multiply(value, value);
    }
}

// The buckets identify residues up to sign. The exact comparison resolves
// both hash collisions and the conjugation to use for the output location.
unsigned bucket(Word value, Word p) {
    const Word key = std::min(value, p-value);
    return (key*11400714819323198485ULL) >> 51;
}

void split(const Factor* factors, Word root, const Residues& mod,
           Index trial, Index* first, Word* hits) {
    Values left, right;
    powers(factors, root, left, mod);
    powers(factors+count, root, right, mod);
    const Word two = mod.multiply(2, mod.scale);
    const Word common = mod.power(two, degree*shift);
    for (auto& value : right) value = mod.multiply(value, common);
    divide_all(right, side, root, mod);

    std::array<Index, buckets> head{};
    std::array<Index, side> next;
    for (unsigned j = 0; j < side; ++j) {
        auto& top = head[bucket(right[j], mod.p)];
        next[j] = top;
        top = j+1;
    }
    for (unsigned i = 0; i < side; ++i) {
        const Word x = left[i];
        for (Index node = head[bucket(x, mod.p)]; node; node = next[node-1]) {
            const unsigned j = node-1;
            if (x != right[j] && x != mod.p-right[j]) continue;
            const unsigned flip = x != right[j];
            Index& cell = first[(i^flip)*side+(j^flip)];
            if (!cell) cell = trial;
            ++hits[flip];
        }
    }
}

// Independently evaluate w^(2^21) by squaring its ordinary coordinates.
// This path uses neither a square root of -1 nor Montgomery arithmetic.
bool divides(const Factor* factors, unsigned i, unsigned j, Word p) {
    const auto& a = factors[i/2];
    const auto& b = factors[count+j/2];
    const std::int64_t ai = (i&1) ? -std::int64_t(a.imag) : a.imag;
    const std::int64_t bi = (j&1) ? -std::int64_t(b.imag) : b.imag;
    const std::int64_t real = std::int64_t(a.real)*b.real-ai*bi;
    const std::int64_t imag = ai*b.real+bi*a.real;
    Word x = (Double(real+p) << shift) % p;
    Word y = (Double(imag+p) << shift) % p;
    for (unsigned k = 0; k < depth; ++k) {
        const Word next = Double(x+y)*(x+p-y) % p;
        y = Double(2*x)*y % p;
        x = next;
    }
    return (Double(x)*x+Double(p+1-y)*(p+1-y)) % p == 0;
}

void inert(const Factor* factors, const Residues& mod, Index trial,
           Index* first, Word* hits) {
    const Word p = mod.p;
    Values targets;
    for (unsigned j = 0; j < count; ++j) {
        targets[j] = mod.multiply(factors[j].norm, mod.scale);
    }
    const Word unit = ((p+1)/(2*degree)) & 1 ? p-mod.one : mod.one;
    const Word inv_two = mod.multiply((p+1)/2, mod.scale);
    const Word scale = mod.multiply(unit, mod.power(inv_two, 2*shift));
    divide_all(targets, count, scale, mod);
    const Factor* right = factors+count;
    for (unsigned i = 0; i < count; ++i) {
        const Word value = mod.multiply(targets[i], 1);
        if (value < right[0].norm || value > right[count-1].norm) continue;
        auto match = std::lower_bound(right, right+count, value,
            [](const Factor& item, Word norm) { return item.norm < norm; });
        if (match->norm != value) continue;
        ++hits[2];
        const unsigned j = unsigned(match-right);
        for (unsigned row : {2*i, 2*i+1}) {
            for (unsigned col : {2*j, 2*j+1}) {
                if (!divides(factors, row, col, p)) continue;
                Index& cell = first[row*side+col];
                if (!cell) cell = trial;
                ++hits[3];
            }
        }
    }
}
}

extern "C" int twist_screen(const Factor* factors, const Word* primes, const Word* roots,
                            Index length, Index* first, Word* hits) {
    for (unsigned i = 0; i < side; ++i) {
        const auto& a = factors[i];
        if (a.norm >= (1u << 26) || Word(a.real)*a.real+Word(a.imag)*a.imag != a.norm)
            return -1;
        if (i && factors[i-1].norm >= a.norm) return -2;
    }
    for (Index i = 0; i < length; ++i) {
        const Word p = primes[i];
        if (p <= (1u << 26) || p >= (Word(1) << 46) || (i && primes[i-1] >= p))
            return -3;
        const Residues mod(p);
        if ((p-1) % (4*degree) == 0) {
            if (roots[i] >= p || Double(roots[i])*roots[i] % p != p-1) return -4;
            split(factors, mod.multiply(roots[i], mod.scale), mod, i+1, first, hits);
        } else if ((p+1) % (2*degree) == 0) {
            inert(factors, mod, i+1, first, hits);
        } else {
            return -5;
        }
    }
    return 0;
}

extern "C" int verify_twist(const Factor* factors, const Word* primes,
                            Index length, const Index* first) {
    for (unsigned i = 0; i < side; ++i) {
        for (unsigned j = 0; j < side; ++j) {
            const Index trial = first[i*side+j];
            if (trial > length) return -1;
            if (trial && !divides(factors, i, j, primes[trial-1])) return -2;
        }
    }
    return 0;
}
