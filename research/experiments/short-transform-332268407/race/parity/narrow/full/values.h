#pragma once

#include <gmpxx.h>
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace values {
using Digits = std::vector<std::int64_t>;

namespace detail {
constexpr std::size_t exponent = 332268407;
constexpr std::size_t count = 1u << 23;
constexpr std::size_t bytes = (exponent + 7) / 8;
static_assert(bytes == 41533551 && exponent % 8 == 7);

constexpr std::size_t bitOffset(std::size_t i) {
    return (i * exponent + count - 1) / count;
}

constexpr unsigned width(std::size_t i) {
    return static_cast<unsigned>(bitOffset(i + 1) - bitOffset(i));
}
} // namespace detail

inline Digits load(const char* filename) {
    std::ifstream file(filename, std::ios::binary);
    std::vector<std::uint8_t> data(detail::bytes);
    if (!file.read(reinterpret_cast<char*>(data.data()), detail::bytes) ||
        file.peek() != std::char_traits<char>::eof() || file.bad())
        throw std::runtime_error(std::string("Expected a 41533551-byte checkpoint in ") + filename);

    constexpr auto top = (1u << (detail::exponent % 8)) - 1;
    if (data.front() > top ||
        std::all_of(data.begin(), data.end(), [](auto b) { return b == 0; }) ||
        (data.front() == top && std::all_of(data.begin() + 1, data.end(), [](auto b) { return b == 255; })))
        throw std::runtime_error(std::string("Noncanonical or zero checkpoint in ") + filename);

    // Read the unsigned big-endian stream from its least significant end.
    Digits digits(detail::count);
    std::size_t cursor = data.size();
    std::uint64_t pending = 0;
    unsigned available = 0;
    std::int64_t carry = 0;
    for (std::size_t i = 0; i < digits.size(); ++i) {
        const unsigned bits = detail::width(i);
        while (available < bits) {
            pending |= std::uint64_t{data[--cursor]} << available;
            available += 8;
        }
        const auto radix = std::int64_t{1} << bits;
        const auto value = (static_cast<std::int64_t>(pending) & (radix - 1)) + carry;
        pending >>= bits;
        available -= bits;
        carry = value >= radix / 2;
        digits[i] = value - (carry << bits);
    }

    // 2^p is 1 modulo M. Propagate through any run of maximal low digits.
    for (std::size_t i = 0; carry && i < digits.size(); ++i) {
        const unsigned bits = detail::width(i);
        const auto value = digits[i] + carry;
        carry = value == (std::int64_t{1} << (bits - 1));
        digits[i] = value - (carry << bits);
    }
    if (carry) throw std::logic_error("Unresolved cyclic carry");
    return digits;
}

inline mpz_class asNumber(const Digits& digits) {
    if (digits.size() != detail::count) throw std::invalid_argument("Wrong digit count");
    static_assert(GMP_NUMB_BITS == 64);
    constexpr auto limbCount = (detail::exponent + 63) / 64;
    mpz_class value;
    auto* limbs = mpz_limbs_write(value.get_mpz_t(), limbCount);
    mp_size_t written = 0;
    mp_limb_t pending = 0;
    unsigned used = 0;
    std::int64_t carry = 0;
    for (std::size_t i = 0; i < digits.size(); ++i) {
        const unsigned bits = detail::width(i);
        const auto limit = (std::int64_t{1} << (bits - 1)) + (1 << 18);
        if (digits[i] < -limit || digits[i] > limit) {
            mpz_limbs_finish(value.get_mpz_t(), 0);
            throw std::out_of_range("Digit exceeds carry allowance at index " + std::to_string(i));
        }
        const auto digit = digits[i] + carry;
        carry = digit < 0 ? -1 : 0;
        const auto word = static_cast<mp_limb_t>(digit) & ((mp_limb_t{1} << bits) - 1);
        pending |= word << used;
        used += bits;
        if (used >= 64) {
            limbs[written++] = pending;
            used -= 64;
            pending = word >> (bits - used);
        }
    }
    if (used) limbs[written++] = pending;
    mpz_limbs_finish(value.get_mpz_t(), written);
    // |digit_i| < radix_i - 1 guarantees the signed sum is in (-M,M).
    // A final borrow packed the sum plus 2^p, one more than its residue.
    if (carry) --value;
    return value;
}

inline mpz_class square(const mpz_class& value) {
    mpz_class result = value * value;
    mpz_class high;
    while (mpz_sizeinbase(result.get_mpz_t(), 2) > detail::exponent) {
        mpz_fdiv_q_2exp(high.get_mpz_t(), result.get_mpz_t(), detail::exponent);
        mpz_fdiv_r_2exp(result.get_mpz_t(), result.get_mpz_t(), detail::exponent);
        result += high;
    }
    if (mpz_scan0(result.get_mpz_t(), 0) == detail::exponent) result = 0;
    return result;
}
} // namespace values
