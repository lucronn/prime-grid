// Test ord_d(2) <= bound for d = 5*2^j+1 or d = 2^j+5 using short powers of five.
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <gmpxx.h>

using Word = unsigned long;
static_assert(sizeof(Word) == 8 && GMP_NUMB_BITS == 64);
constexpr unsigned block = 24;

static constexpr std::array<Word, block+1> powers() {
    std::array<Word, block+1> p{};
    p[0] = 1;
    for (unsigned i = 1; i <= block; ++i) p[i] = p[i-1]*5;
    return p;
}
constexpr auto five = powers();

struct Detector {
    const Word j;
    const Word high;
    const Word low;
    const Word limit;
    const mpz_class modulus;
    mpz_class value = 1;
    mpz_class scratch;
    Word blocks = 0;
    Word replays = 0;

    Detector(Word shift, Word top, Word bound)
        : j(shift), high(top), low(6-top), limit(bound),
          modulus((mpz_class(high) << j)+low) {
        if (j < 128 || (high != 1 && high != 5)) throw std::invalid_argument("shape");
    }

    // Reduce a single-limb multiple via 2^j*high = -low mod d.
    void advance(Word factor) {
        auto x = value.get_mpz_t();
        mpz_mul_ui(x, x, factor);
        mpz_tdiv_q_2exp(scratch.get_mpz_t(), x, j);
        const Word overflow = scratch.get_ui();
        mpz_fdiv_r_2exp(x, x, j);
        if (high == 5) {
            const Word top = overflow % 5;
            if (top & 1) mpz_setbit(x, j);
            if (top & 2) mpz_setbit(x, j+1);
            if (top & 4) mpz_setbit(x, j+2);
        }
        mpz_sub_ui(x, x, (overflow/high)*low);
        if (mpz_sgn(x) < 0) mpz_add(x, x, modulus.get_mpz_t());
    }

    Word try_lift(Word k, const mpz_class& lift) const {
        if (lift == 0) return 0;
        const Word a = mpz_scan1(lift.get_mpz_t(), 0);
        if (a >= j || mpz_sizeinbase(lift.get_mpz_t(), 2) > a+64) return 0;
        const mpz_class odd = lift >> a;
        const Word magnitude = odd.get_ui();
        for (unsigned s = 0; s < block; ++s) {
            if (magnitude != five[s] || (odd < 0) != bool(s & 1)) continue;
            const Word b = k-s;
            const Word r = high == 5 ? b*j+a : b*j-a;
            if (r && r <= limit) return r;
        }
        return 0;
    }

    // At a match, value = (-5)^s 2^a - h*d for 0 <= s < block.
    // Small a forces the value close to an endpoint. Otherwise the
    // bottom limb determines the signed correction h exactly.
    Word detect(Word k) {
        const auto x = value.get_mpz_t();
        const Word bits = mpz_sizeinbase(x, 2);
        if (bits <= 120) {
            if (Word r = try_lift(k, value)) return r;
        }
        if (bits >= j && (mpz_scan0(x, 120) >= j || mpz_scan1(x, 3) >= j)) {
            if (Word r = try_lift(k, value-modulus)) return r;
        }
        const Word limb = value.get_ui();
        const Word bound = low*five[block-1];
        if (limb <= bound && limb % low == 0) {
            ++replays;
            return try_lift(k, value-(limb/low)*modulus);
        }
        const Word opposite = Word(0)-limb;
        if (opposite <= bound && opposite % low == 0) {
            ++replays;
            return try_lift(k, value+(opposite/low)*modulus);
        }
        return 0;
    }

    Word search() {
        const Word max_b = high == 5 ? limit/j : (limit+j-1)/j;
        for (Word k = block; k < max_b+block; k += block) {
            advance(five[block]);
            ++blocks;
            if (Word answer = detect(k)) return answer;
        }
        return 0;
    }

    void verify() {
        for (Word s = 0; s < block; ++s) {
            for (Word a = 0; a < j; ++a) {
                mpz_class target = mpz_class(five[s]) << a;
                if (s & 1) target = -target;
                mpz_mod(value.get_mpz_t(), target.get_mpz_t(), modulus.get_mpz_t());
                Word expected = high == 5 ? (block-s)*j+a : (block-s)*j-a;
                if (detect(block) != expected) throw std::logic_error("missed synthetic match");
                target = (value*five[block]) % modulus;
                advance(five[block]);
                if (value != target) throw std::logic_error("incorrect reduction");
            }
        }
    }
};

int main() {
    for (Word j : {128, 129, 191, 192, 255, 257, 513}) {
        for (Word high : {1, 5}) Detector(j, high, 1000000).verify();
    }
    Word shift, top, bound;
    while (std::cin >> shift >> top >> bound) {
        Detector test(shift, top, bound);
        const Word answer = test.search();
        std::cout << shift << ' ' << top << ' ' << answer << ' '
                  << test.blocks << ' ' << test.replays << ' ' << test.value.get_ui() << '\n';
    }
}
