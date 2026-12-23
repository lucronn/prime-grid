#pragma once
#include <cstdint>

namespace grid {
using Word = std::uint64_t;
using Double = __uint128_t;

// For odd moduli below 2^62 and reduced inputs, a product plus its
// Montgomery correction fits in 128 bits and needs at most one subtraction.
struct Residues {
    Word p, negative_inverse, one, scale;
    explicit Residues(Word prime) : p(prime) {
        Word inverse = 1;
        for (int i = 0; i < 6; ++i) inverse *= 2-p*inverse;
        negative_inverse = -inverse;
        one = -p % p;
        scale = Double(one)*one % p;
    }

    Word multiply(Word x, Word y) const {
        const Double value = Double(x)*y;
        const Word correction = Word(value)*negative_inverse;
        const Word result = Word((value+Double(correction)*p) >> 64);
        return result >= p ? result-p : result;
    }

    Word power(Word base, Word exponent) const {
        Word result = one;
        while (exponent) {
            if (exponent & 1) result = multiply(result, base);
            base = multiply(base, base);
            exponent >>= 1;
        }
        return result;
    }
};
}
