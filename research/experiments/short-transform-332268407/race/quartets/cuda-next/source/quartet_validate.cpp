// Independent integer checks for the selected four-factor Proth base.
// Compile as host C++17 and link with -lgmpxx -lgmp.
#include <gmpxx.h>
#include <array>
#include <cstdint>
#include <cstdio>
#include "quartet_schedule.h"

namespace {
using Word = unsigned long;
using Wide = unsigned __int128;
static_assert(sizeof(Word) == 8);
constexpr int depth = 22;
constexpr Word length = 1UL << depth;
constexpr Word odd = quartet_radix::D;
constexpr int shift = 53;
constexpr Wide radix = Wide(odd) << shift;
constexpr Wide limit = radix + (1UL << 24);
constexpr Word primes[] = {2130706433, 2113929217, 2088763393,
                           2013265921, 1811939329, 1711276033};

// The first three fields already distinguish every signed digit within
// the bound. Independently require the other three fields to encode it.
bool digit(const uint32_t* input, mpz_class& value) {
    constexpr Word p = primes[0], q = primes[1], r = primes[2];
    constexpr Word inv_p = 2113929091, inv_pq = 417756812;
    constexpr Wide product = Wide(p*q)*r;
    static_assert(p*inv_p % q == 1 && (p*q % r)*inv_pq % r == 1);
    static_assert(product > 2*limit);
    const Word a = input[0], b = input[length], c = input[2*length];
    if (a >= p || b >= q || c >= r) return false;
    const Word pair = a + p*((b + q - a%q)*inv_p % q);
    const Wide x = pair + Wide(p*q)*((c + r - pair%r)*inv_pq % r);
    const bool negative = x > product/2;
    const Wide magnitude = negative ? product-x : x;
    if (magnitude > limit) return false;
    for (int j = 3; j < 6; ++j) {
        const Word m = primes[j];
        Word rem = magnitude % m;
        if (negative && rem) rem = m-rem;
        if (rem != input[j*length]) return false;
    }
    value = Word(magnitude >> 64);
    value <<= 64;
    value += Word(magnitude);
    if (negative) value = -value;
    return true;
}

// B = 2^53 * odd. Keep only the odd part of each multiplier in the
// product tree and apply its power of two with a shift.
struct Radix {
    std::array<mpz_class, depth+1> powers;

    Radix() {
        powers[0] = odd;
        for (int i = 1; i <= depth; ++i) powers[i] = powers[i-1]*powers[i-1];
    }

    bool unpack(const uint32_t* input, mpz_class& value) const {
        std::array<mpz_class, depth+1> lower;
        for (Word i = 0; i < length; ++i) {
            if (!digit(input+i, value)) {
                std::fprintf(stderr, "Invalid digit at %lu\n", i);
                return false;
            }
            int level = 0;
            for (Word blocks = i; blocks & 1; blocks >>= 1) {
                value *= powers[level];
                value <<= Word(shift) << level;
                value += lower[level];
                ++level;
            }
            value.swap(lower[level]);
        }
        value.swap(lower[depth]);
        return true;
    }

    // For N = 1+H*R with R = 2^(53L), the low base-R digit of any
    // quotient D/N equals D mod R. Remove it and repeat. Two digits
    // cover every possible quotient here since |D| < 32*N^2 < N*R^2.
    bool divisible(mpz_class& difference) const {
        constexpr Word bits = shift*length;
        difference = abs(difference);
        mpz_class low;
        for (int i = 0; i < 2 && difference != 0; ++i) {
            mpz_fdiv_r_2exp(low.get_mpz_t(), difference.get_mpz_t(), bits);
            difference >>= bits;
            difference -= powers[depth]*low;
            if (difference < 0) return false;
        }
        return difference == 0;
    }
};

bool verify(const uint32_t* before, const uint32_t* after, unsigned multiplier, bool prefix) {
    if (!before || !after || (multiplier != 1 && multiplier != 3)) return false;
    static const Radix base;
    mpz_class x, y;
    if (!base.unpack(before, x) || !base.unpack(after, y)) return false;
    if (prefix) {
        mpz_class seed;
        mpz_ui_pow_ui(seed.get_mpz_t(), 3, quartet_schedule::prefix.first >> 1);
        // The seed may already exceed N. Square the bounded representative.
        seed -= x;
        if (!base.divisible(seed)) return false;
    }
    x *= x;
    x *= multiplier;
    x -= y;
    return base.divisible(x);
}
}

bool verify_result(const uint32_t* before, const uint32_t* after, unsigned mult) {
    return verify(before, after, mult, false);
}

bool verify_prefix(const uint32_t* before, const uint32_t* after) {
    return verify(before, after, quartet_schedule::multiplier, true);
}
