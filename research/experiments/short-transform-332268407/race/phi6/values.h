#pragma once

#include <gmpxx.h>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

namespace values {
using Digits = std::vector<std::int64_t>;

namespace detail {
constexpr std::size_t m = 169869312;
constexpr std::size_t pairs = 4718592;
constexpr unsigned bits = 36;
constexpr std::int64_t limit = (std::int64_t{1} << 35) + (1 << 24);
static_assert(bits * pairs == m && m % 64 == 0 && GMP_NUMB_BITS == 64);
} // namespace detail

inline mpz_class modulus() {
    // R = 2^m, N = (R - 1) R + 1.
    mpz_class n = 1;
    n <<= detail::m;
    --n;
    n <<= detail::m;
    ++n;
    return n;
}

inline mpz_class asNumber(const Digits& digits) {
    if (digits.size() != 2 * detail::pairs)
        throw std::invalid_argument("Wrong number of interleaved digits");

    constexpr mp_size_t half = detail::m / 64;
    constexpr mp_limb_t mask = (mp_limb_t{1} << detail::bits) - 1;
    mpz_class result;
    auto* limbs = mpz_limbs_write(result.get_mpz_t(), 2 * half);
    std::size_t written = 0;
    mp_limb_t pending = 0;
    unsigned used = 0;
    std::int64_t carry = 0;
    // Pack x first, then y. A borrow out of the last x belongs in y[0].
    for (std::size_t lane = 0; lane < 2; ++lane) {
        for (std::size_t i = lane; i < digits.size(); i += 2) {
            if (digits[i] < -detail::limit || digits[i] > detail::limit) {
                mpz_limbs_finish(result.get_mpz_t(), 0);
                throw std::out_of_range("Digit exceeds carry allowance at index " + std::to_string(i));
            }
            const auto digit = digits[i] + carry;
            carry = digit < 0 ? -1 : 0;
            const auto word = static_cast<mp_limb_t>(digit) & mask;
            pending |= word << used;
            used += detail::bits;
            if (used >= 64) {
                limbs[written++] = pending;
                used -= 64;
                pending = word >> (detail::bits - used);
            }
        }
    }

    // The signed sum has magnitude at most limit*(R²-1)/(2^36-1) < N.
    // A negative sum is packed with R² added. Replace that offset with N.
    if (carry) {
        mpn_sub_1(limbs + half, limbs + half, half, 1);
        mpn_add_1(limbs, limbs, 2 * half, 1);
    }
    mpz_limbs_finish(result.get_mpz_t(), 2 * half);
    return result;
}

inline mpz_class square(const mpz_class& value) {
    constexpr auto m = detail::m;
    mpz_class result = value * value;
    mpz_class high;
    // R³ = -1 mod N. A canonical input needs at most one such fold.
    while (mpz_sizeinbase(result.get_mpz_t(), 2) > 3 * m) {
        mpz_tdiv_q_2exp(high.get_mpz_t(), result.get_mpz_t(), 3 * m);
        mpz_tdiv_r_2exp(result.get_mpz_t(), result.get_mpz_t(), 3 * m);
        result -= high;
    }
    // Now |high| < R in the split at R². Substitute R² = R - 1 mod N.
    mpz_tdiv_q_2exp(high.get_mpz_t(), result.get_mpz_t(), 2 * m);
    mpz_tdiv_r_2exp(result.get_mpz_t(), result.get_mpz_t(), 2 * m);
    result -= high;
    high <<= m;
    result += high;

    // |result| <= R² - 1 + (R - 1)² = 2N - 2.
    static const mpz_class n = modulus();
    while (result < 0) result += n;
    if (result >= n) result -= n;
    return result;
}
} // namespace values
