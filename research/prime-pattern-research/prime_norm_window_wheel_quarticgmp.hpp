#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>
#include <gmp.h>

namespace quartic_gmp {

struct Integer {
    mpz_t value;
    Integer() { mpz_init(value); }
    ~Integer() { mpz_clear(value); }
    Integer(const Integer&) = delete;
    Integer& operator=(const Integer&) = delete;
};

// Append signed digits at ceil(j*a/n) directly into little-endian GMP limbs.
// Distinct bit positions keep the signed accumulator within 128 bits even
// for a full int64_t at every position. Arithmetic shifts retain the borrow.
inline void pack(mpz_ptr out, const std::vector<std::int64_t>& digits, int top, mp_bitcnt_t a) {
    static_assert(GMP_NUMB_BITS == 64 && (__int128_t(-1) >> 64) == -1);
    const std::size_t n = digits.size()/4;
    const unsigned step = unsigned(a/n);
    const std::size_t increment = a%n;
    std::size_t remainder = n-1;
    unsigned held = 0;
    __int128_t pending = 0;
    mp_size_t used = 0;
    mp_limb_t* limbs = mpz_limbs_write(out, mp_size_t(4*a/64)+2);
    for (std::int64_t digit : digits) {
        pending += __int128_t(digit)*(__int128_t(1) << held);
        held += step;
        remainder += increment;
        if (remainder >= n) {
            remainder -= n;
            ++held;
        }
        while (held >= 64) {
            limbs[used++] = mp_limb_t(pending);
            pending >>= 64;
            held -= 64;
        }
    }
    pending += __int128_t(top)*(__int128_t(1) << held);
    limbs[used++] = mp_limb_t(pending);
    limbs[used++] = mp_limb_t(pending >> 64);
    if (pending < 0) mpn_neg(limbs, limbs, used);
    mpz_limbs_finish(out, pending < 0 ? -used : used);
}

// q*(N-X^4) = q + X^2*(t*X*q + v*q). Only v needs a small multiplication.
inline void tail(mpz_ptr result, mpz_srcptr q, mp_bitcnt_t a, int t, int v) {
    mpz_mul_2exp(result, q, a);
    if (t < 0) mpz_neg(result, result);
    if (v < 0) mpz_submul_ui(result, q, -static_cast<long>(v));
    else mpz_addmul_ui(result, q, v);
    mpz_mul_2exp(result, result, 2*a);
    mpz_add(result, result, q);
}

inline bool divisible(mpz_ptr z, mpz_ptr q, mp_bitcnt_t a, int t, int v) {
    Integer correction;
    if (a < 20) {
        mpz_set_ui(q, 1);
        tail(correction.value, q, a, t, v);
        mpz_mul_2exp(q, q, 4*a);
        mpz_add(q, q, correction.value);
        return mpz_divisible_p(z, q) != 0;
    }

    // For a >= 20 and any signed 32-bit v, |N-X^4| < X^4/4.
    // Round q = z/X^4 to nearest, then replace z by z-q*N. For |q|>=2
    // its magnitude decreases by at least one third. For |q|<=1 the new
    // magnitude is below N, so zero is the only acceptable remainder.
    for (;;) {
        if (mpz_tstbit(z, 4*a-1)) {
            mpz_cdiv_q_2exp(q, z, 4*a);
            mpz_cdiv_r_2exp(z, z, 4*a);
        } else {
            mpz_fdiv_q_2exp(q, z, 4*a);
            mpz_fdiv_r_2exp(z, z, 4*a);
        }
        if (mpz_sgn(q) == 0) return mpz_sgn(z) == 0;
        tail(correction.value, q, a, t, v);
        mpz_sub(z, z, correction.value);
        if (mpz_cmpabs_ui(q, 1) == 0) return mpz_sgn(z) == 0;
    }
}

} // namespace quartic_gmp

// For X=2^a check X^2*output = scale*input^2 modulo X^4+tX^3+vX^2+1.
// Both top digits are signed coefficients of X^4.
inline bool verify_square(const std::vector<std::int64_t>& input, int top_in,
                          const std::vector<std::int64_t>& output, int top_out,
                          int a, int t, int v, int scale) {
    if (input.empty() || input.size() != output.size() || input.size()%4 ||
        a <= 0 || input.size()/4 > std::size_t(a) || (t != -1 && t != 1))
        return false;
    const mp_bitcnt_t width = a;
    quartic_gmp::Integer packed, difference;
    quartic_gmp::pack(packed.value, input, top_in, width);
    mpz_mul(difference.value, packed.value, packed.value);
    mpz_mul_si(difference.value, difference.value, scale);
    quartic_gmp::pack(packed.value, output, top_out, width);
    mpz_mul_2exp(packed.value, packed.value, 2*width);
    mpz_sub(difference.value, difference.value, packed.value);
    return quartic_gmp::divisible(difference.value, packed.value, width, t, v);
}
