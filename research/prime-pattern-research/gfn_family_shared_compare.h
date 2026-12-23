// Exact equality for two unscaled ordinary images of the same public radix.
// A malformed image is an exception, including after an unequal prefix.
#pragma once
#include "gfn_discovery_ordinary_compare.h"

#if !defined(__CUDA_ARCH__)
namespace shared_equality {
inline bool same(const unsigned* left, const unsigned* right, std::size_t n) {
    namespace detail = ordinary_compare::detail;
    namespace plan = ordinary_constants;
    detail::require(left && right && n && n <= plan::length, "shared image shape");
    const auto bytes = 12*n*sizeof(unsigned);
    detail::require(detail::disjoint(left, bytes, right, bytes), "shared image overlap");
    const mpz_class base(plan::radix);
    const detail::Lift lift(plan::primes, nullptr, 3*base/2);
    mpz_class x, y, diff, carry = 0, incoming, remainder;
    bool equal = true;
    for (std::size_t i = 0; i < n; ++i) {
        lift.read(x, left+i, n);
        lift.read(y, right+i, n);
        if (!equal) continue;
        // D_i + u_(i-1) = C u_i, u_(-1) = -u_(n-1).
        // For congruent images (C-1) max|u_i| <= 3C, hence |u_i| <= 3.
        diff = x-y+carry;
        mpz_fdiv_qr(carry.get_mpz_t(), remainder.get_mpz_t(),
                    diff.get_mpz_t(), base.get_mpz_t());
        if (i == 0) {
            incoming = -remainder;
            if (2*remainder > base) {
                incoming += base;
                ++carry;
            }
            equal = abs(incoming) <= 3;
        } else {
            equal = remainder == 0;
        }
        equal = equal && abs(carry) <= 3;
    }
    return equal && carry == -incoming;
}
} // namespace shared_equality
#endif
