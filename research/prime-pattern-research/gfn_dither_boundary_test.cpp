// Short-ring GMP oracle for gfn_dither_boundary.h.
#include "gfn_dither_boundary.h"
#include <algorithm>
#include <iostream>
#include <random>

namespace {
using Z = mpz_class;
using dither_boundary::decode;
using dither_boundary::encode;
constexpr uint32_t primes[] = {
    2130706433, 2113929217, 1012924417, 1004535809, 998244353, 985661441,
    975175681, 962592769, 950009857, 943718401, 935329793
};
std::size_t cases = 0, digits = 0, rejects = 0;

void require(bool ok) {
    if (!ok) throw std::runtime_error("boundary oracle disagreement");
}

template<class F>
void reject(F operation) {
    try {
        operation();
    } catch (const std::invalid_argument&) {
        ++rejects;
        return;
    }
    throw std::runtime_error("accepted an invalid boundary");
}

Z canonical(const Z& value, const Z& modulus) {
    return (value % modulus + modulus) % modulus;
}

struct Image {
    std::size_t n;
    std::vector<uint32_t> words;
    std::vector<uint8_t> parity;

    explicit Image(std::size_t size) : n(size), words(n*11), parity(n) {}

    // Solve 2^64 * word = x mod q by exact division after adding a
    // multiple of q. This avoids using the encoder's modular scale.
    void put(std::size_t i, const Z& x) {
        parity[i] = canonical(x, 2).get_ui();
        const Z scale = Z(1) << 64;
        for (std::size_t j = 0; j < 11; ++j) {
            const Z q = primes[j];
            Z inverse;
            require(mpz_invert(inverse.get_mpz_t(), q.get_mpz_t(), scale.get_mpz_t()));
            const Z multiple = canonical(-x*inverse, scale);
            words[j*n+i] = canonical((x+q*multiple)/scale, q).get_ui();
        }
    }
};

void trial(uint32_t d, std::size_t n, gmp_randclass& random, std::mt19937& draws_rng) {
    Z base, modulus;
    const Z original = Z(d)*256;
    mpz_pow_ui(base.get_mpz_t(), original.get_mpz_t(), 4);
    mpz_pow_ui(modulus.get_mpz_t(), original.get_mpz_t(), 4*n);
    ++modulus;
    std::vector<uint16_t> draws(n);
    Image actual(n), expected(n);
    const auto read = [&] { return decode(d, n, actual.words.data(), actual.parity.data()); };
    const auto test = [&](const Z& value) {
        const Z target = canonical(value, modulus);
        Z x = target == modulus-1 ? Z(-1) : target;
        std::vector<Z> ordinary(n), g(n);
        for (std::size_t i = 0; i < n; ++i) {
            ordinary[i] = x % base;
            x /= base;
            const Z numerator = (ordinary[i] << 16)+draws[i]*base;
            const Z denominator = base << 16;
            mpz_fdiv_q(g[i].get_mpz_t(), numerator.get_mpz_t(), denominator.get_mpz_t());
        }
        for (std::size_t i = 0; i < n; ++i) {
            const Z incoming = i ? g[i-1] : Z(-g.back());
            expected.put(i, ordinary[i]+incoming-base*g[i]);
        }
        encode(value, d, n, draws.data(), actual.words.data(), actual.parity.data());
        require(actual.words == expected.words && actual.parity == expected.parity);
        require(read() == target);
        ++cases;
        digits += n;
    };

    test(0);
    test(-1);
    test(modulus-1);
    test(-2*modulus+1);
    for (uint16_t draw : {0, 1, 32768, 65535}) {
        std::fill(draws.begin(), draws.end(), draw);
        test(-1);
        const Z threshold = (65536-draw)*(base >> 16);
        for (int delta : {-1, 0, 1}) test(threshold+delta);
        test((modulus-2)/(base-1)*(base/2));
    }
    for (int sample = 0; sample < 6; ++sample) {
        for (auto& draw : draws) draw = uint16_t(draws_rng());
        const Z value = random.get_z_range(5*modulus);
        test(value-2*modulus);
    }

    for (std::size_t j = 0; j < 11; ++j) {
        auto& word = actual.words[j*n+n-1];
        const uint32_t saved = word;
        word = (word+1) % primes[j];
        reject(read);
        word = saved+primes[j];
        reject(read);
        word = saved;
    }
    actual.parity[0] ^= 1;
    reject(read);
    actual.parity[0] = 2;
    reject(read);

    const Z limit = base+base/(1 << 19)+46000;
    for (int sign : {-1, 1}) {
        Z value = 0;
        for (std::size_t i = 0; i < n; ++i) {
            actual.put(i, sign*limit);
            value = value*base+sign*limit;
        }
        require(read() == canonical(value, modulus));
        actual.put(n/2, sign*(limit+1));
        reject(read);
    }
}
} // namespace

int main() {
    constexpr uint32_t low = 3256033567u, high = 3536515888u;
    gmp_randclass random(gmp_randinit_mt);
    random.seed(442031UL);
    std::mt19937 draws_rng(3081352000u);
    for (uint32_t d : {low, 3256033660u, 3536515844u, high})
        for (std::size_t n = 1; n <= 128; n *= 2)
            trial(d, n, random, draws_rng);
    uint32_t words[11]{};
    uint8_t bit = 0;
    uint16_t draw = 0;
    reject([&] { decode(low-1, 1, words, &bit); });
    reject([&] { encode(0, high+1, 1, &draw, words, &bit); });
    for (std::size_t n : {0, 3, 1 << 22}) {
        reject([&] { decode(low, n, words, &bit); });
        reject([&] { encode(0, low, n, &draw, words, &bit); });
    }
    reject([&] { decode(low, 1, nullptr, &bit); });
    reject([&] { decode(low, 1, words, nullptr); });
    reject([&] { encode(0, low, 1, nullptr, words, &bit); });
    reject([&] { encode(0, low, 1, &draw, nullptr, &bit); });
    reject([&] { encode(0, low, 1, &draw, words, nullptr); });
    std::cout << "Matched images " << cases << ", digits " << digits
              << ", field words " << digits*11 << ", invalid cases rejected " << rejects << '\n';
}
