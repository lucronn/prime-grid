// Independent GMP checks for plans.json rank 0. Build as host C++17,
// then link the benchmark with -lgmpxx -lgmp.
#include <gmpxx.h>

#include <array>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <utility>

namespace {
using Word = unsigned long;
using Wide = unsigned __int128;
static_assert(sizeof(Word) == 8);
constexpr unsigned depth = 20;
constexpr Word m = 1UL << depth;
constexpr Word count = 4*m;
constexpr Word odd = 79200457;
constexpr Word shift = 53;
constexpr Wide bound = (Wide(odd) << shift) + 5;
constexpr Word fields[] = {907018241, 938475521, 943718401,
                           975175681, 985661441, 1053818881};

// The 80-bit digit bound lets us check a field with two 64-bit remainders.
template<Word prime>
Word residue(Wide magnitude, bool negative) {
    const Word high = Word(magnitude >> 32) % prime;
    const Word reduced = ((high << 32) + uint32_t(magnitude)) % prime;
    return negative && reduced ? prime - reduced : reduced;
}

// The first three fields uniquely determine the signed digit. Check that
// the remaining three fields also contain its canonical residues.
bool digit(const uint32_t* input, mpz_class& value) {
    constexpr Word p = fields[0], q = fields[1], r = fields[2];
    constexpr Word inv_p = 782062964, inv_pq = 134821543;
    constexpr Wide product = Wide(p*q)*r;
    static_assert(p < q && p*inv_p % q == 1 && (p*q % r)*inv_pq % r == 1);
    static_assert(product > 2*bound);
    const Word a = input[0], b = input[count], c = input[2*count];
    if (a >= p || b >= q || c >= r) return false;
    const Word pair = a + p*((b + q - a)*inv_p % q);
    const Wide lifted = pair + Wide(p*q)*((c + r - pair%r)*inv_pq % r);
    const bool negative = lifted > product/2;
    const Wide magnitude = negative ? product - lifted : lifted;
    if (magnitude >= bound ||
        input[3*count] != residue<fields[3]>(magnitude, negative) ||
        input[4*count] != residue<fields[4]>(magnitude, negative) ||
        input[5*count] != residue<fields[5]>(magnitude, negative)) return false;

    value = Word(magnitude >> 64);
    value <<= 64;
    value += Word(magnitude);
    if (negative) value = -value;
    return true;
}

struct Radix {
    // powers[i] is the odd part of B^(2^i). powers[depth] belongs to W=B^m.
    std::array<mpz_class, depth+2> powers;
    mpz_class odd_fifth;

    Radix() {
        powers[0] = odd;
        for (unsigned i = 1; i < powers.size(); ++i)
            powers[i] = powers[i-1]*powers[i-1];
        odd_fifth = powers[depth+1]*powers[depth+1]*powers[depth];
    }

    mpz_class unpack(const uint32_t* input) const {
        if (!input) throw std::runtime_error("Null Phi10 residue");
        std::array<mpz_class, depth+3> lower;
        mpz_class value;
        for (Word i = 0; i < count; ++i) {
            if (!digit(input+i, value))
                throw std::runtime_error("Invalid Phi10 digit at " + std::to_string(i));
            unsigned level = 0;
            for (Word blocks = i; blocks & 1; blocks >>= 1) {
                value *= powers[level];
                value <<= shift << level;
                value += lower[level];
                ++level;
            }
            value.swap(lower[level]);
        }
        return std::move(lower[depth+2]);
    }

    // N divides D iff W^5+1 divides (W+1)D. Write W^5+1=1+H*R,
    // R=2^(5*53*m). The quotient's low radix-R digit must equal the
    // dividend mod R. Subtract that multiple and shift out the zero block.
    // Each input has |x|<2W^4, so |D|/N < 100W^4 < R^2 for both checks.
    bool divisible(mpz_class difference) const {
        if (difference == 0) return true;
        constexpr Word bits = 5*shift*m;
        difference = abs(difference);
        difference += (difference*powers[depth]) << (shift*m);
        mpz_class low;
        for (int i = 0; i < 2 && difference != 0; ++i) {
            mpz_fdiv_r_2exp(low.get_mpz_t(), difference.get_mpz_t(), bits);
            difference >>= bits;
            difference -= odd_fifth*low;
            if (difference < 0) return false;
        }
        return difference == 0;
    }
};

const Radix& radix() {
    static const Radix instance;
    return instance;
}
}  // namespace

void verify_prefix(const uint32_t* step26, const uint32_t* step27) {
    const auto& base = radix();
    mpz_class seed;
    // The first 28 exponent bits are 148562114, ending in a zero.
    mpz_ui_pow_ui(seed.get_mpz_t(), 11, 74281057);
    if (!base.divisible(seed - base.unpack(step26)))
        throw std::runtime_error("Phi10 step 26 does not match the witness power");
    if (!base.divisible(seed*seed - base.unpack(step27)))
        throw std::runtime_error("Phi10 step 27 does not match the first reduction");
}

void verify_square(const uint32_t* before, const uint32_t* after, unsigned multiplier) {
    if (multiplier != 1 && multiplier != 11)
        throw std::runtime_error("Invalid Phi10 witness multiplier");
    const auto& base = radix();
    const mpz_class input = base.unpack(before);
    if (!base.divisible(multiplier*(input*input) - base.unpack(after)))
        throw std::runtime_error("Phi10 square mismatch");
}
