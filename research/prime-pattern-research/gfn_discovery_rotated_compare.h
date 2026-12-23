// Exact host equality of compact Y = (S/C)X and ordinary X modulo C^n + 1.
#pragma once

#include <cstddef>
#include <cstdint>
#include "gfn_discovery_ordinary_compare.h"

namespace rotated_compare {
#if defined(__CUDA_ARCH__)
void compare(const unsigned*, const std::uint8_t*, const unsigned*, std::size_t);
void check(const unsigned*, const std::uint8_t*, const unsigned*);
#else
inline void compare(const unsigned* compact, const std::uint8_t* bits,
                    const unsigned* ordinary, std::size_t n) {
    namespace plan = ordinary_constants;
    using ordinary_compare::detail::Big;
    using ordinary_compare::detail::Lift;
    using ordinary_compare::detail::disjoint;
    using ordinary_compare::detail::require;

    require(n && n<=plan::length && compact && bits && ordinary,"image shape");
    const auto a = 11*n*sizeof(unsigned), b = 12*n*sizeof(unsigned);
    require(disjoint(compact,a,bits,n) && disjoint(ordinary,b,bits,n) &&
            disjoint(compact,a,ordinary,b),"image overlap");

    const Big base(plan::radix);
    Big scale = 1;
    for (int j=0; j<5; ++j) scale *= plan::fields[j];
    const Big limit = 2*scale+1;
    require(plan::multiplier==0 && base>2*limit,"rotated carry capacity");
    Big modulus;
    mpz_powm_ui(modulus.get_mpz_t(),base.get_mpz_t(),n,scale.get_mpz_t());
    ++modulus;
    require(gcd(modulus,scale)==1,"noninvertible checkpoint scale");

    const Lift small(plan::fields,plan::scales,base);
    const Lift wide(plan::primes,nullptr,2*base);
    Big y, x, difference, carry, remainder, previous, wrap;
    // D = JY - S*X represents zero iff D = (C-J)k for integer carries.
    // Indeed C-J has determinant C^n+1, the index of the evaluation kernel.
    // (C-1) max|k| <= (1+2S)C implies max|k| <= limit < C/2.
    // The nearest quotient D_i/C therefore recovers k_i independently.
    for (std::size_t i=0; i<n; ++i) {
        const auto j = i ? i-1 : n-1;
        small.read(y,compact+j,n);
        require(bits[j]==mpz_odd_p(y.get_mpz_t()),"compact parity");
        wide.read(x,ordinary+i,n);
        if (i==0) y = -y;
        difference = y-scale*x;
        mpz_fdiv_qr(carry.get_mpz_t(),remainder.get_mpz_t(),
                    difference.get_mpz_t(),base.get_mpz_t());
        if (2*remainder>base) {
            remainder -= base;
            ++carry;
        }
        require(abs(carry)<=limit,"carry bound");
        if (i==0) wrap = remainder;
        else require(remainder==-previous,"carry equation");
        previous = carry;
    }
    require(wrap==previous,"negative wrap");
}

inline void check(const unsigned* compact, const std::uint8_t* bits, const unsigned* ordinary) {
    compare(compact,bits,ordinary,ordinary_constants::length);
}
#endif
} // namespace rotated_compare
