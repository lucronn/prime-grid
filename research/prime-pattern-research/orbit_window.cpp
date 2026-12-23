// Screen both signs of every short binary relation of the specified width.
#include <gmpxx.h>
#include <cstdint>
#include <iostream>
#include <limits>

using Integer = mpz_class;
using Word = unsigned long;

struct Counts {
    Word pairs = 0, tests = 0, small = 0, possible = 0;
};

static Word bits(const Integer &x) {
    return mpz_sizeinbase(x.get_mpz_t(), 2);
}

static void check(const Integer &difference, Word odd, Word v, Word cutoff,
                  Counts &counts) {
    Integer modulus = abs(difference);
    if (modulus == 0) {
        ++counts.possible;
        return;
    }
    if (modulus <= cutoff) return;
    Integer residue = 2;
    mpz_powm_ui(residue.get_mpz_t(), residue.get_mpz_t(), v, modulus.get_mpz_t());
    Integer divisor = gcd(modulus, odd*residue-1);
    ++counts.tests;
    if (divisor > cutoff) ++counts.possible;
    else if (divisor > 1) ++counts.small;
}

static Counts screen(Word odd, Word v, Word width, Word cutoff) {
    Counts counts;
    Integer power = 1;
    for (Word q = 0; bits(power) <= width; ++q, power *= odd) {
        // q=0 uses positive r only. Otherwise v >= width ensures q*v+r > 0.
        const long first = q == 0 ? 1 : long(bits(power))-long(width);
        for (long r = first; r < long(width); ++r) {
            Integer left = power;
            Integer right = 1;
            if (r < 0) left <<= -r;
            else right <<= r;
            ++counts.pairs;
            // The two smaller half-powers already cover A^2-B^2.
            if (q % 2 || r % 2)
                check(left-right, odd, v, cutoff, counts);
            check(left+right, odd, v, cutoff, counts);
        }
    }
    return counts;
}

int main() {
    Word odd, v, width, cutoff;
    while (std::cin >> std::ws && !std::cin.eof()) {
        if (!(std::cin >> odd >> v >> width >> cutoff) || odd < 3 || odd % 2 == 0
            || odd > (1ul << 28) || width == 0 || width > 4096 || v < width
            || v > std::numeric_limits<int>::max() || cutoff == 0)
            return 2;
        Counts counts = screen(odd, v, width, cutoff);
        std::cout << counts.pairs << ' ' << counts.tests << ' '
                  << counts.small << ' ' << counts.possible << '\n';
    }
}

