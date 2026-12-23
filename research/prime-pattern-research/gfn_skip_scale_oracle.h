#pragma once

// Full-length, field-major host oracle for the scaled two-group GFN square.
// Include before the harness and link with -lgmpxx -lgmp.
#include <gmpxx.h>
#include <array>
#include <cstdint>
#include <functional>
#include <iostream>
#include <stdexcept>
#include <string>

namespace scale_oracle {
using Big = mpz_class;
using Word = std::uint32_t;
constexpr int length = 1 << 21;
constexpr int half = length / 2;
constexpr std::array<Word, 11> primes = {
    1103626241, 1102053377, 1099431937, 1095761921, 1092616193, 1091043329,
    1085276161, 1083703297, 1074266113, 1056440321, 1053818881
};
static_assert(sizeof(long) >= 8, "the GMP scalar operations need 64-bit long");

[[noreturn]] inline void reject(const char* what, int i, int field = -1) {
    std::string message = "scale oracle: " + std::string(what) + " at index " + std::to_string(i);
    if (field >= 0) message += ", field " + std::to_string(field);
    throw std::runtime_error(message);
}

inline unsigned long residue(const Big& x, Word q) {
    return mpz_fdiv_ui(x.get_mpz_t(), q);
}

inline unsigned long inverse(const Big& x, Word q) {
    Big result;
    if (!mpz_invert(result.get_mpz_t(), x.get_mpz_t(), Big(q).get_mpz_t()))
        throw std::runtime_error("scale oracle: nonunit constant");
    return result.get_ui();
}

inline long signed_word(Word word) {
    return long(word) - (long(word >> 31) << 32);
}

struct Fixture {
    Big radix, slope, origin, first = 1, second = 1;
    std::array<Big, 6> cofactor;
    std::array<unsigned long, 11> encode, tail{};

    explicit Fixture(int shift) {
        if (shift != 1 && shift != 4) throw std::invalid_argument("scale oracle: shift");
        Big base = shift == 1 ? 425666959249ul : 55826137939ul;
        base <<= shift;
        mpz_pow_ui(radix.get_mpz_t(), base.get_mpz_t(), 4);
        slope = 2*(radix/(64*length))+1;
        origin = 37-radix/49;
        for (int j=0; j<11; ++j) {
            (j < 6 ? first : second) *= primes[j];
            encode[j] = inverse(Big(1) << 64, primes[j]);
        }
        // Digits are origin + i*slope + [i >= half]. Every even diagonal
        // has opposite parities in its two halves. All odd coefficients are even.
        if (32*abs(origin) >= radix || 32*abs(origin+(length-1)*slope+1) >= radix ||
            1000L*length*radix*radix >= 995*1024*first*second)
            throw std::runtime_error("scale oracle: unguarded affine fixture");
        for (int j=0; j<6; ++j) cofactor[j] = first/primes[j];
        for (int j=6; j<11; ++j) {
            const auto q = primes[j];
            tail[j] = ((1ul << 32) % q)*inverse(first*(second/q), q) % q;
        }
    }

    // [X^i] L(X)H(X) for two length-half arithmetic progressions
    // of identical slope and initial values b and c.
    Big product(int i, Big b, Big c) const {
        Big a = slope;
        if (i >= half) {
            i = 2*half-2-i;
            b += a*(half-1);
            c += a*(half-1);
            a = -a;
        }
        const Big t = i;
        return (t+1)*b*c + a*(b+c)*(t*(t+1)/2) + a*a*((t-1)*t*(t+1)/6);
    }

    Big coefficient(int i) const {
        // (L+X^half H)^2 = L^2-H^2+2 X^half L H modulo X^length+1.
        const Big upper = origin+half*slope+1;
        const Big cross = product(i ^ half, origin, upper);
        return product(i, origin, origin)-product(i, upper, upper)+(i < half ? -2 : 2)*cross;
    }
};

inline void prepare(int shift, Word* input, std::uint8_t* parity, std::uint16_t* draws) {
    const Fixture fixture(shift);
    Word random = 20261221u + Word(shift);
    for (int i=0; i<length; ++i) {
        random = 1664525u*random+1013904223u;
        draws[i] = std::uint16_t(4*(random >> 18)+2);
        parity[i] = std::uint8_t(mpz_odd_p(fixture.origin.get_mpz_t()) ^ (i & 1) ^ (i >= half));
    }
    for (int j=0; j<11; ++j) {
        const auto q = primes[j];
        const auto unit = fixture.encode[j];
        auto x = residue(fixture.origin, q)*unit % q;
        const auto delta = residue(fixture.slope, q)*unit % q;
        for (int i=0; i<length; ++i) {
            if (i == half) x = (x+unit) % q;
            input[j*length+i] = Word(x)-Word(x > q/2 ? q : 0);
            x += delta;
            if (x >= q) x -= q;
        }
    }
}

struct Check {
    Fixture fixture;
    int multiplier;
    const Word* transformed;
    const Word* output;
    const std::uint8_t* next;
    const std::uint16_t* draws;
    Big denominator, tolerance;
    int adjacent = 0;

    Check(int shift, int a, const Word* images, const Word* dest,
          const std::uint8_t* bits, const std::uint16_t* table)
        : fixture(shift), multiplier(a), transformed(images), output(dest),
          next(bits), draws(table), denominator(fixture.radix << 16),
          tolerance(denominator*2457/100000000000ul) {
        if (a != 1 && a != 3) throw std::invalid_argument("scale oracle: multiplier");
    }

    void lift(Big& k, int i) const {
        k = 0;
        for (int j=0; j<6; ++j) {
            const long u = signed_word(transformed[j*length+i]);
            if (4*std::abs(u) > 3l*primes[j]) reject("S image range", i, j);
            if (u < 0) mpz_submul_ui(k.get_mpz_t(), fixture.cofactor[j].get_mpz_t(), -u);
            else mpz_addmul_ui(k.get_mpz_t(), fixture.cofactor[j].get_mpz_t(), u);
        }
    }

    // Exact divisibility checks all six S fields at once. Since C-X is
    // invertible in each field, checking the full cycle fixes every image.
    void digit(Big& d, int i, const Big& c, const Big& k, const Big& prior) const {
        for (int j=6; j<11; ++j) {
            const long t = signed_word(transformed[j*length+i]);
            const long q = primes[j];
            if (4*std::abs(t) > 3*q) reject("T image range", i, j);
            if (residue(c, primes[j])*fixture.tail[j] % q != static_cast<unsigned long>(t < 0 ? t+q : t))
                reject("T square image", i, j);
        }
        d = c+prior;
        mpz_submul(d.get_mpz_t(), fixture.radix.get_mpz_t(), k.get_mpz_t());
        if (!mpz_divisible_p(d.get_mpz_t(), fixture.first.get_mpz_t()))
            reject("S division or wrap", i);
        mpz_divexact(d.get_mpz_t(), d.get_mpz_t(), fixture.first.get_mpz_t());
        d *= multiplier;
    }

    // A neighboring floor is allowed only within the certified projection
    // error. Its parity follows from the following output bit, even at wrap.
    long correction(int i, const Big& d, const Big& k, int following_parity) {
        if ((draws[i] & 3) != 2) reject("off-grid draw", i);
        const Big numerator = (d << 16)+draws[i]*fixture.radix;
        Big h, rem;
        mpz_fdiv_qr(h.get_mpz_t(), rem.get_mpz_t(), numerator.get_mpz_t(), denominator.get_mpz_t());
        if (rem <= tolerance || rem >= denominator-tolerance) {
            const int bit = next[(i+1) % length] ^ following_parity ^ mpz_odd_p(k.get_mpz_t());
            if (bit != mpz_odd_p(h.get_mpz_t())) {
                h += rem <= tolerance ? -1 : 1;
                ++adjacent;
            }
        }
        if (abs(h) > 14) reject("correction range", i);
        return h.get_si();
    }

    long correction(int i, const Big& d, const Big& k) {
        return correction(i,d,k,i & 1);
    }

    void check_output(int i, Big& d, long previous, long h) const {
        d += previous;
        d -= fixture.radix*h;
        if (abs(d) > fixture.radix) reject("digit envelope", i);
        if (next[i] != mpz_odd_p(d.get_mpz_t())) reject("output parity", i);
        for (int j=0; j<11; ++j) {
            const long q = primes[j];
            const long y = signed_word(output[j*length+i]);
            if (std::abs(y) >= q) reject("output range", i, j);
            if (residue(d, primes[j])*fixture.encode[j] % q != static_cast<unsigned long>(y < 0 ? y+q : y))
                reject("output residue", i, j);
        }
    }

    using DigitSink = std::function<void(int, const Big&)>;

    void run(const DigitSink& save = {}) {
        Big prior, k, d;
        lift(prior, length-2);
        lift(k, length-1);
        digit(d, length-1, fixture.coefficient(length-1), k, prior);
        const long last = correction(length-1, d, k);
        long previous = -last;
        prior = -k;
        adjacent = 0;
        for (int start : {0, half}) {
            // Each half of the square is cubic. Advance by three exact additions.
            Big c = fixture.coefficient(start);
            Big delta = fixture.coefficient(start+1)-c;
            Big second = fixture.coefficient(start+2)-c-2*delta;
            const Big third = fixture.coefficient(start+3)-c-3*delta-3*second;
            for (int i=start; i<start+half; ++i) {
                lift(k, i);
                digit(d, i, c, k, prior);
                const long h = correction(i, d, k);
                check_output(i,d,previous,h);
                if (save) save(i,d);
                previous = h;
                prior.swap(k);
                if (i+1 == start+half && c != fixture.coefficient(i)) reject("cubic endpoint", i);
                c += delta;
                delta += second;
                second += third;
            }
        }
        if (previous != last) reject("cyclic correction", length-1);
    }
};

inline void verify(int shift, int multiplier, const Word* transformed,
                   const Word* output, const std::uint8_t* next, const std::uint16_t* draws,
                   const Check::DigitSink& save = {}) {
    Check test(shift, multiplier, transformed, output, next, draws);
    test.run(save);
    std::cout << "Scale oracle shift " << shift << ", multiplier " << multiplier
              << ", coefficients " << length << ", input and output words each "
              << primes.size()*length << ", adjacent floors " << test.adjacent << '\n';
}
} // namespace scale_oracle
