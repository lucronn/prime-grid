// Batch the two blinded challenges over moduli k*2^m-1.
#include <gmpxx.h>

#include <algorithm>
#include <array>
#include <cstring>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using Big = mpz_class;
using Word = mp_limb_t;
using Bits = mp_bitcnt_t;
static_assert(GMP_NUMB_BITS == 64 && sizeof(unsigned long) == 8 && sizeof(Bits) >= 8);

static void check(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

// Return the canonical representative even for signed scalar combinations.
// If |value| = low + 2^m*(q*k+r), replace the upper part by q + 2^m*r.
static void canonical(Big& value, Bits m, Word k, const Big& n) {
    const bool negative = value < 0;
    if (negative) mpz_neg(value.get_mpz_t(), value.get_mpz_t());
    Big high = value >> m;
    if (high != 0) {
        const Word rem = mpz_tdiv_q_ui(high.get_mpz_t(), high.get_mpz_t(), k);
        check(mpz_sizeinbase(high.get_mpz_t(), 2) <= m, "quotient too large");
        const size_t whole = m/64;
        const unsigned offset = m%64;
        Word* raw = mpz_limbs_modify(value.get_mpz_t(), whole+2);
        if (offset) {
            raw[whole] = (raw[whole] & ((Word(1) << offset)-1)) | (rem << offset);
            raw[whole+1] = rem >> (64-offset);
        } else {
            raw[whole] = rem;
            raw[whole+1] = 0;
        }
        mpz_limbs_finish(value.get_mpz_t(), whole+2);
        value += high;
        if (value >= n) value -= n;
    }
    if (negative && value != 0) value = n-value;
}

struct Fold {
    Bits m;
    unsigned degree;
    size_t limbs;
    std::vector<Word> parts;
    Big high;

    Fold(Bits width, unsigned d, const Big& value)
        : m(width), degree(d), limbs((m+63)/64), parts((d+1)*limbs),
          high(value >> ((d+1)*m)) {
        check(degree >= 1 && degree <= 13 && value >= 0, "bad fold");
        check(mpz_sizeinbase(high.get_mpz_t(), 2) <= 1554, "oversized tail");
        const size_t length = mpz_size(value.get_mpz_t());
        for (unsigned j=0; j<=degree; ++j) {
            const size_t first = j*m/64;
            if (first >= length) break;
            const unsigned shift = j*m%64;
            const Word* src = mpz_limbs_read(value.get_mpz_t())+first;
            Word* dst = parts.data()+j*limbs;
            const size_t count = std::min(limbs, length-first);
            if (shift) {
                mpn_rshift(dst, src, count, shift);
                if (length-first > count) dst[count-1] |= src[count] << (64-shift);
            } else {
                std::memcpy(dst, src, count*sizeof(Word));
            }
            if (m%64) dst[limbs-1] &= (Word(1) << (m%64))-1;
        }
    }

    // Evaluate C0*k^degree + ... + Cd + 2^m*high. Delay the final
    // reduction until both terms of a challenge have been combined.
    Big evaluate(Word k) const {
        constexpr size_t tile = 512;
        std::array<Word, tile> scratch[2];
        std::array<Word, 13> carry{};
        Big result;
        Word* out = mpz_limbs_write(result.get_mpz_t(), limbs+26);
        for (size_t start=0; start<limbs; start+=tile) {
            const size_t width = std::min(tile, limbs-start);
            const Word* src = parts.data()+start;
            for (unsigned j=0; j<degree; ++j) {
                Word* dst = j+1 == degree ? out+start : scratch[j%2].data();
                const Word* next = parts.data()+(j+1)*limbs+start;
                Word extra = mpn_add_1(dst, next, width, carry[j]);
                carry[j] = extra+mpn_addmul_1(dst, src, width, k);
                src = dst;
            }
        }
        Big upper = 0;
        for (unsigned j=0; j<degree; ++j) upper = upper*k+carry[j];
        upper <<= 64;
        upper += out[limbs-1];
        upper += high << (m-64*(limbs-1));
        const size_t count = mpz_size(upper.get_mpz_t());
        check(count <= 27, "fold carry overflow");
        if (count) std::memcpy(out+limbs-1, mpz_limbs_read(upper.get_mpz_t()), count*sizeof(Word));
        mpz_limbs_finish(result.get_mpz_t(), limbs-1+count);
        return result;
    }
};

struct Challenge {
    Fold blind, linear, quadratic;

    static Challenge prepare(Bits m, unsigned power, const Big& root, const Big& mask) {
        const Big product = root*mask;
        return {Fold(m, 1, mask), Fold(m, power+1, product),
                Fold(m, 2*power+1, product*root)};
    }

    void project(Word k, const Big& n, const Big& scale, const Big& shift,
                 Big& x, Big& z) const {
        z = linear.evaluate(k);
        x = quadratic.evaluate(k);
        if (scale != 1) {
            z *= scale;
            x *= scale*scale;
        }
        const Big mask = blind.evaluate(k);
        mpz_addmul(x.get_mpz_t(), shift.get_mpz_t(), mask.get_mpz_t());
        canonical(x, blind.m, k, n);
        canonical(z, blind.m, k, n);
    }
};

static Big read_hex(Bits width, bool allow_negative) {
    std::string text;
    check(bool(std::cin >> text), "missing integer");
    Big value(text, 16);
    check(allow_negative || value >= 0, "negative seed");
    check(mpz_sizeinbase(value.get_mpz_t(), 2) <= width, "integer out of range");
    return value;
}

int main() try {
    Bits m;
    unsigned cases;
    while (std::cin >> m >> cases) {
        check(m >= 2048 && m <= 332192808 && m%2 == 0, "bad width");
        const Bits bits = 2*m+222;
        const Big a_seed = read_hex(bits, false);
        const Big b_seed = read_hex(bits, false);
        const Big v_seed = read_hex(bits, false);
        const Big w_seed = read_hex(bits, false);
        const auto first = Challenge::prepare(m, 2, a_seed, b_seed);
        const Big y = a_seed*(w_seed*w_seed);
        const auto second = Challenge::prepare(m, 6, y, v_seed);
        for (unsigned i=0; i<cases; ++i) {
            Word k;
            check(bool(std::cin >> k) && k >= (1ul << 30) && k < (1ul << 31), "bad k");
            const Big a = read_hex(128, true);
            const Big d = read_hex(128, true);
            const Big other_d = read_hex(128, true);
            const Big n = (Big(k) << m)-1;
            Big x, z, other_x, other_z;
            first.project(k, n, 1, d, x, z);
            second.project(k, n, a, other_d, other_x, other_z);
            std::cout << x.get_str(16) << ' ' << z.get_str(16) << ' '
                      << other_x.get_str(16) << ' ' << other_z.get_str(16) << '\n';
        }
    }
    return 0;
} catch (const std::exception& ex) {
    std::cerr << ex.what() << '\n';
    return 1;
}
