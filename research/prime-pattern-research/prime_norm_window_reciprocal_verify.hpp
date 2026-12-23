#pragma once

#include "prime_norm_window_reciprocal_oracle.hpp"
#include <gmp.h>

namespace reciprocal {
namespace detail {

struct ChainInteger {
    mpz_t value;
    ChainInteger() { mpz_init(value); }
    ~ChainInteger() { mpz_clear(value); }
    ChainInteger(const ChainInteger&) = delete;
    ChainInteger& operator=(const ChainInteger&) = delete;
};

// Pack canonical 36-bit digits directly into GMP storage. A final borrow
// represents subtraction of B^length, so negate at exactly that bit width.
inline void importChainRow(mpz_ptr result, const std::int64_t* row, std::size_t length) {
    static_assert(GMP_NUMB_BITS == 64);
    const mp_size_t size = (length * 36 + 63) / 64;
    mp_limb_t* words = mpz_limbs_write(result, size);
    unsigned __int128 pending = 0;
    unsigned held = 0;
    std::int64_t carry = 0;
    std::size_t next = 0;
    for (std::size_t i = 0; i < length; ++i) {
        if (row[i] < -halfRadix - 1 || row[i] > halfRadix) {
            mpz_limbs_finish(result, 0);
            throw std::runtime_error("reciprocal chain digit out of range at " + std::to_string(i));
        }
        const std::int64_t digit = row[i] + carry;
        carry = digit < 0 ? -1 : 0;
        pending |= static_cast<unsigned __int128>(digit & (radix - 1)) << held;
        held += 36;
        if (held >= 64) {
            words[next++] = static_cast<mp_limb_t>(pending);
            pending >>= 64;
            held -= 64;
        }
    }
    if (held) words[next] = static_cast<mp_limb_t>(pending);
    if (carry) {
        mpn_neg(words, words, size);
        if (held) words[next] &= (mp_limb_t{1} << held) - 1;
    }
    mpz_limbs_finish(result, carry ? -size : size);
}

inline void chainModulus(mpz_ptr out, mpz_srcptr u, mp_bitcnt_t width) {
    mpz_set_ui(out, 1);
    mpz_mul_2exp(out, out, width);
    mpz_add(out, out, u);
    mpz_mul_2exp(out, out, width);
    mpz_add_ui(out, out, 1);
}

inline void chainSquare(mpz_ptr x, mpz_ptr work, mpz_srcptr u, mp_bitcnt_t width,
                        unsigned factor) {
    mpz_mul(work, x, x);
    ChainInteger bottom, top;
    // X^2 = c0 + c1 L + c2 L^2 + c3 L^3.  L^-1 = -L-u and L^2 = -uL-1.
    mpz_fdiv_r_2exp(bottom.value, work, width);
    mpz_fdiv_q_2exp(top.value, work, 3 * width);
    mpz_fdiv_q_2exp(work, work, width);
    mpz_fdiv_r_2exp(x, work, 2 * width);
    mpz_sub(x, x, top.value);
    mpz_submul(x, bottom.value, u);
    mpz_addmul(bottom.value, top.value, u);
    mpz_mul_2exp(work, bottom.value, width);
    mpz_sub(x, x, work);
    mpz_mul_ui(x, x, factor);

    // Only tiny controls can have u^2 comparable with L.
    if (width < 2 * mpz_sizeinbase(u, 2) + 14) {
        chainModulus(work, u, width);
        mpz_mod(x, x, work);
        return;
    }
    // Subtract round(x/L^2) times the modulus. Here |q| <= 12(u+2)+1,
    // so the additional |q|(uL+1) beyond centering is below .001 L^2.
    mpz_fdiv_q_2exp(top.value, x, 2 * width);
    if (mpz_tstbit(x, 2 * width - 1)) mpz_add_ui(top.value, top.value, 1);
    mpz_mul_2exp(work, top.value, 2 * width);
    mpz_sub(x, x, work);
    mpz_mul(bottom.value, top.value, u);
    mpz_mul_2exp(work, bottom.value, width);
    mpz_sub(x, x, work);
    mpz_sub(x, x, top.value);
}

} // namespace detail

inline void checkChain(const std::int64_t* start, const std::int64_t* end, unsigned m,
                       const std::uint64_t* taps, unsigned count, unsigned factor, unsigned steps) {
    if (!start || !end || !taps || !m || !count || count > detail::maxTaps ||
        (factor != 1 && factor != 3 && factor != 6))
        throw std::runtime_error("invalid reciprocal chain parameters");
    for (unsigned j = 0; j < count; ++j)
        if (taps[j] >= detail::radix) throw std::runtime_error("tap exceeds 36 bits");

    const mp_bitcnt_t width = mp_bitcnt_t{36} * m;
    const std::size_t length = std::size_t{2} * m;
    detail::ChainInteger x, work, u;
    mpz_import(u.value, count, -1, sizeof(*taps), 0, 64 - 36, taps);
    detail::importChainRow(x.value, start, length);
    for (unsigned step = 0; step < steps; ++step)
        detail::chainSquare(x.value, work.value, u.value, width, factor);

    // Redundant signed digits can represent either side of a modular wrap.
    // Both integers have magnitude below P, hence the only differences are 0 or ±P.
    detail::importChainRow(work.value, end, length);
    mpz_sub(x.value, x.value, work.value);
    if (mpz_sgn(x.value)) {
        detail::chainModulus(work.value, u.value, width);
        if (mpz_cmpabs(x.value, work.value) != 0)
            throw std::runtime_error("GMP reciprocal chain endpoint mismatch");
    }
}

} // namespace reciprocal
