#pragma once

#include "../eff-prime-search/quartet_pairs.h"

#include <cassert>

using quartet_pairs::ScaledProduct;
using quartet_pairs::Wide;
using quartet_pairs::Word;
constexpr Wide radix = Wide(1) << 64;

struct Lift {
    Word lo, hi;

    // The represented residue is B times the radix, split in base q.
    Lift(Wide base, Word q) {
        Wide low = base % q * radix;
        lo = low % q;
        hi = (low/q + (base/q % q)*radix) % q;
    }

    void square(const ScaledProduct& mul) {
        const Word q = mul.q;
        const Wide z = Wide(lo)*lo;
        const Word adjustment = Word(z)*mul.neg_inverse;
        const Word reduced = (z + Wide(adjustment)*q) >> 64;
        const Wide cross = 2*Wide(lo)*hi + radix - adjustment;
        const Word correction = Word(cross)*mul.neg_inverse;
        Word next = (cross + Wide(correction)*q) >> 64;
        if (next >= q) next -= q;
        // Subtract the added radix, add one for a wrapped low digit.
        if (reduced < q) next = next ? next-1 : q-1;
        hi = next;
        lo = reduced < q ? reduced : reduced-q;
    }
};

inline Word power(Word base, Word degree, Word q) {
    Word result = 1;
    while (degree) {
        if (degree & 1) result = Wide(result)*base % q;
        degree >>= 1;
        base = Wide(base)*base % q;
    }
    return result;
}

template<int depth>
void lift_control() {
    constexpr Word exponent = Word(1) << depth;
    constexpr Word q = 167772161;
    const ScaledProduct mul(q);
    const Word root = power(3, (q-1)/(2*exponent), q);
    const Word target = power(root, exponent, q*q);
    assert(target % q == q-1);
    const Word slope = exponent*power(root, exponent-1, q) % q;
    const Word lift = (q-(target+1)/q)*power(slope, q-2, q) % q;
    const Lift minus_one(q*q-1, q);
    for (int j = 0; j < 4; ++j) {
        const Word base = root + ((lift+j) % q)*q;
        Lift test(base, q);
        for (int k = 0; k < depth; ++k) test.square(mul);
        const Lift expected(power(base, exponent, q*q), q);
        assert(test.lo == expected.lo && test.hi == expected.hi);
        assert(test.lo == minus_one.lo && (test.hi == minus_one.hi) == (j == 0));
    }
}
