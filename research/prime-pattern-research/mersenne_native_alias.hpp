// Fixture for the 10M FFT3161 checksum and its independently linked fallback.
#pragma once

Words aliasInput() {
    // Complementary pairs reinforce each other only at coefficient zero.
    constexpr unsigned pairs = 5u << 20;
    constexpr Word magnitude = Word(13) << 31;
    std::mt19937 random(141421);
    std::vector<Word> digits(2*pairs);
    for (unsigned j = 0; j <= pairs/2; ++j) {
        const Word d = (random() & 1) ? magnitude : -magnitude;
        digits[2*j] = digits[2*((pairs-j)%pairs)] = d;
    }
    digits[0] = magnitude;
    auto input = compactBits(digits, exponent);
    if (expandBits(input, 2*pairs, exponent) != digits || input[0] == UINT32_MAX)
        throw std::runtime_error("invalid symmetric input");
    return input;
}

enum class Band { flat, signedUnit, evenDisplacement };

std::vector<int> mirroredSigns(unsigned length, u32 seed) {
    std::vector<int> signs(length);
    for (unsigned i = 0; i < length/2; ++i) {
        seed = 1664525u*seed + 1013904223u;
        signs[i] = signs[length-1-i] = (seed >> 31) ? -1 : 1;
    }
    return signs;
}

Words cancellingInput(unsigned separation, unsigned length, Band shape) {
    // In this prefix every digit occupies exactly 39 bits. Squaring two
    // disjoint bands gives three disjoint copies of their convolution.
    static_assert(exponent == 39*(10u << 20) - 11);
    if (separation < 2*length || separation%13 ||
        11*(2*separation + 2*length) >= (10u << 20))
        throw std::runtime_error("triangles outside the uniform prefix");
    std::vector<Word> digits(10u << 20);
    const auto first = mirroredSigns(256, 3);
    const auto second = mirroredSigns(512, 1);
    for (unsigned j = 0; j < length; ++j) {
        Word d = Word(1) << 37;
        if (shape == Band::evenDisplacement) {
            d = (Word(229) << 30) * first[j%256] * second[j/256];
        } else if (shape == Band::signedUnit) {
            d = Word(7) << 35;
            // Product of four palindromic length-16 sign patterns.
            for (unsigned index = j; index; index >>= 4) {
                unsigned r = index & 15;
                if (r == 1 || r == 2 || r == 13 || r == 14) d = -d;
            }
        }
        digits[j] = -d;
        digits[j+separation] = d/2;
    }
    auto input = compactBits(digits, exponent);
    if (expandBits(input, digits.size(), exponent) != digits)
        throw std::runtime_error("invalid cancelling input");
    return input;
}

mpz_class asInteger(const Words& words) {
    mpz_class value;
    mpz_import(value.get_mpz_t(), words.size(), -1, sizeof(u32), 0, 0, words.data());
    return value;
}

mpz_class reducedProduct(const mpz_class& a, const mpz_class& b) {
    const mpz_class modulus = (mpz_class(1) << exponent) - 1;
    const mpz_class product = a*b;
    mpz_class result = (product & modulus) + (product >> exponent);
    if (result >= modulus) result -= modulus;
    return result;
}
