// Full interval sweeps at single modular evaluation points. Compiled by the replay.
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <string>

using Word = std::uint64_t;
using Wide = __uint128_t;
constexpr Word q = 50331707, ring = q*q, phi = q*(q-1);
constexpr Word grid_prime = 1261007895663738881ULL;
constexpr Word count = 1UL << 23;

template<Word modulus>
Word mul(Word a, Word b) {
    return Wide(a) * b % modulus;
}

// A dense table for each of the four base-8192 digits of a reduced exponent.
struct Powers {
    static constexpr Word radix = 8192;
    std::array<std::array<Word, radix>, 4> digits;

    explicit Powers(Word x) {
        for (auto& row : digits) {
            row[0] = 1;
            for (Word i = 1; i < radix; ++i) row[i] = mul<ring>(row[i-1], x);
            x = mul<ring>(row.back(), x);
        }
    }

    Word operator()(Word exponent) const {
        assert(exponent < phi);
        Word result = 1;
        for (const auto& row : digits) {
            result = mul<ring>(result, row[exponent % radix]);
            exponent /= radix;
        }
        return result;
    }
};

template<Word radix>
Word inverse_three_power(Word d) {
    // Newton lifting doubles the known number of trits at every step.
    assert(d % 3 == 1);
    Word inv = 1;
    for (Word step = 3; step < radix; step *= step) {
        Word modulus = step*step;
        Word product = Wide(d)*inv % modulus;
        inv = Wide(inv)*(modulus + 2 - product) % modulus;
    }
    assert(mul<radix>(inv, d) == 1);
    return inv;
}

template<Word radix>
void section() {
    Word y_radix, y_phi, y_ring, residue, inv_radix, mark, x;
    std::cin >> y_radix >> y_phi >> y_ring >> residue >> inv_radix >> mark >> x;
    assert(residue && residue < radix && mul<phi>(inv_radix, radix) == 1);
    Powers powers(x);
    Word marker = 1 + q*mul<q>(mark, radix);
    Word common = mul<ring>(marker, powers((y_phi+5) % phi));
    Word step = powers(6);
    Word numerator = 0, denominator = 1;
    for (Word i = 0; i < count; ++i) {
        Word offset = 6*i + 5;
        Word inverse = inverse_three_power<radix>((y_radix + offset) % radix);
        Word u = mul<radix>(inverse, residue);
        Word b = mul<phi>(inv_radix, mul<phi>(y_phi + offset, u) + phi - residue % phi);
        Word term = mul<ring>(y_ring + offset + 6, 1 + q*mul<q>(mark, u));
        term = mul<ring>(term, powers(b));
        Word factor = (ring + 1 - common) % ring;
        numerator = (mul<ring>(numerator, factor) + mul<ring>(denominator, term)) % ring;
        denominator = mul<ring>(denominator, factor);
        common = mul<ring>(common, step);
    }
    assert(std::gcd(denominator, q) == 1);
    std::cout << numerator << " " << denominator << "\n";
}

void zero_bits() {
    Word node, constant;
    std::cin >> node >> constant;
    Word numerator = 0, denominator = 1;
    for (Word j = 0; j < count; ++j) {
        Word factor = (ring + 1 - node) % ring;
        Word term = mul<ring>(node, constant + 6*j);
        numerator = (mul<ring>(numerator, factor) + mul<ring>(denominator, term)) % ring;
        denominator = mul<ring>(denominator, factor);
        node = mul<ring>(node, 64);
    }
    std::cout << numerator << " " << denominator << "\n";
}

void mean_node() {
    Word first, step, outer;
    std::cin >> first >> step >> outer;
    Word weight = 1, numerator = 0, denominator = 1;
    for (Word j = 0; j < count; ++j) {
        Word factor = (grid_prime + 1 - first) % grid_prime;
        numerator = (mul<grid_prime>(numerator, factor)
                     + mul<grid_prime>(denominator, weight)) % grid_prime;
        denominator = mul<grid_prime>(denominator, factor);
        weight = mul<grid_prime>(weight, 128);
        first = mul<grid_prime>(first, step);
    }
    assert(denominator != 0);
    std::cout << mul<grid_prime>(outer, numerator) << " " << denominator << "\n";
}

int main() {
    std::string mode;
    while (std::cin >> mode) {
        if (mode == "mean") mean_node();
        else if (mode == "zeros") zero_bits();
        else if (mode == "16") section<43046721>();
        else if (mode == "32") section<1853020188851841>();
        else return 1;
        std::cout.flush();
    }
}
