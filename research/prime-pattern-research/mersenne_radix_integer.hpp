#pragma once

#include <gmp.h>

#include <cstddef>
#include <cstdint>
#include <random>
#include <stdexcept>
#include <vector>

namespace integer {

using Words = std::vector<std::uint64_t>;

namespace detail {

inline std::size_t word_count(unsigned exponent) {
    if (!exponent) throw std::invalid_argument("expected a positive exponent");
    return (std::size_t(exponent) + 63) / 64;
}

inline std::uint64_t high_mask(unsigned exponent) {
    return UINT64_MAX >> ((64 - exponent % 64) % 64);
}

inline void check_words(const Words& x, unsigned exponent) {
    if (x.size() != word_count(exponent) || (x.back() & ~high_mask(exponent))) {
        throw std::invalid_argument("expected a padded p-bit integer");
    }
}

}  // namespace detail

// Least significant word first. Keep leading zero bits to sample all p-bit strings.
inline Words input(unsigned exponent, std::uint32_t seed) {
    Words x(detail::word_count(exponent));
    std::mt19937_64 rng(seed);
    for (auto& word : x) word = rng();
    x.back() &= detail::high_mask(exponent);
    return x;
}

inline Words multiply(const Words& x, const Words& y, unsigned exponent) {
    detail::check_words(x, exponent);
    detail::check_words(y, exponent);
    Words result(x.size());
    mpz_t high, low;
    mpz_inits(high, low, nullptr);
    mpz_import(high, x.size(), -1, sizeof(x[0]), 0, 0, x.data());
    if (&x == &y) {
        mpz_mul(low, high, high);
    } else {
        mpz_t factor;
        mpz_init(factor);
        mpz_import(factor, y.size(), -1, sizeof(y[0]), 0, 0, y.data());
        mpz_mul(low, high, factor);
        mpz_clear(factor);
    }
    mpz_fdiv_q_2exp(high, low, exponent);
    mpz_fdiv_r_2exp(low, low, exponent);
    mpz_add(low, low, high);

    // x,y <= M = 2^p - 1 gives high <= M - 1 and low part <= M.
    // Reuse the high buffer for M. A single subtraction normalizes the fold.
    mpz_set_ui(high, 0);
    mpz_setbit(high, exponent);
    mpz_sub_ui(high, high, 1);
    if (mpz_cmp(low, high) >= 0) mpz_sub(low, low, high);
    mpz_export(result.data(), nullptr, -1, sizeof(result[0]), 0, 0, low);
    mpz_clears(high, low, nullptr);
    return result;
}

inline Words square(const Words& x, unsigned exponent) {
    return multiply(x, x, exponent);
}

inline void balanced(const Words& x, unsigned exponent, std::vector<std::int64_t>& digits) {
    detail::check_words(x, exponent);
    const std::size_t n = digits.size();
    if (n > exponent / 2 || 50 * n < exponent) {
        throw std::invalid_argument("digit widths must be between 2 and 50 bits");
    }
    auto boundary = [=](std::size_t j) {
        return unsigned((std::uint64_t(j) * exponent + n - 1) / n);
    };
    unsigned start = 0;
    std::int64_t carry = 0;
    for (std::size_t j = 0; j < n; ++j) {
        const unsigned end = boundary(j + 1);
        const unsigned width = end - start;
        const unsigned shift = start % 64;
        std::uint64_t bits = x[start / 64] >> shift;
        if (shift + width > 64) bits |= x[start / 64 + 1] << (64 - shift);
        const std::int64_t base = std::int64_t(1) << width;
        const auto value = std::int64_t(bits & (base - 1)) + carry;
        carry = value >= base / 2;
        digits[j] = value - carry * base;
        start = end;
    }

    // 2^p = 1 modulo M. A final carry leaves the highest digit <= 0,
    // so the wrap must terminate within one additional pass.
    for (std::size_t j = 0; carry && j < n; ++j) {
        const auto base = std::int64_t(1) << (boundary(j + 1) - boundary(j));
        digits[j] += carry;
        carry = digits[j] >= base / 2;
        digits[j] -= carry * base;
    }
}

}  // namespace integer
