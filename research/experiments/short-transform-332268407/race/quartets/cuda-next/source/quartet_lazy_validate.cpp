// Compare the two redundant digit encodings of a residue modulo B^L+1.
#include <cstdint>
#include <cstdio>
#include "quartet_radix.h"

namespace quartet_equivalence {
using Integer = __int128;
constexpr uint64_t length = 1UL << 22;
constexpr Integer radix = Integer(quartet_radix::D) << 53;

struct Basis {
    uint64_t prime[6];
    uint64_t inverse_p_mod_q;
    uint64_t inverse_pq_mod_r;
    Integer bound;
};

constexpr Basis original = {{2130706433, 2113929217, 2088763393,
                             2013265921, 1811939329, 1711276033},
                            2113929091, 417756812, radix + (1UL << 24)};
constexpr Basis lazy = {{998244353, 985661441, 943718401,
                         935329793, 918552577, 897581057},
                        657107549, 36297251, radix/2 + (1UL << 24) + 1};

// The first three residues determine a unique signed digit in the allowed
// range. Check the remaining three against it, including canonical form.
template<const Basis& basis>
bool decode(const uint32_t* input, Integer& digit) {
    constexpr uint64_t p = basis.prime[0], q = basis.prime[1], r = basis.prime[2];
    constexpr Integer product = Integer(p*q)*r;
    static_assert(p*basis.inverse_p_mod_q % q == 1);
    static_assert((p*q % r)*basis.inverse_pq_mod_r % r == 1);
    static_assert(product > 2*basis.bound);
    const uint64_t a = input[0], b = input[length], c = input[2*length];
    if (a >= p || b >= q || c >= r) return false;
    const uint64_t pair = a + p*((b+q-a%q)*basis.inverse_p_mod_q % q);
    digit = pair + Integer(p*q)*((c+r-pair%r)*basis.inverse_pq_mod_r % r);
    if (digit > product/2) digit -= product;
    if (digit < -basis.bound || digit > basis.bound) return false;
    for (int j = 3; j < 6; ++j) {
        const uint64_t m = basis.prime[j];
        Integer rem = digit % m;
        if (rem < 0) rem += m;
        if (rem != input[j*length]) return false;
    }
    return true;
}
} // namespace quartet_equivalence

bool verify_equivalent(const uint32_t* old_fields, const uint32_t* new_fields,
                       const uint8_t* parity) {
    using namespace quartet_equivalence;
    if (!old_fields || !new_fields || !parity) return false;
    // |T_i| < 2(B-1) bounds the total difference by 2(B^L-1). For a
    // multiple of B^L+1 the quotient and every carry lie in {-1,0,1}.
    static_assert(original.bound + lazy.bound < 2*(radix-1));
    int initial = 0, carry = 0;
    for (uint64_t i = 0; i < length; ++i) {
        Integer x, y;
        if (!decode<original>(old_fields+i, x) || !decode<lazy>(new_fields+i, y)
                || parity[i] != (static_cast<unsigned>(y) & 1U)) {
            std::fprintf(stderr, "Invalid field or parity at digit %u\n", unsigned(i));
            return false;
        }
        const Integer difference = x-y;
        if (i == 0) {
            // B is divisible by four. T_0+c_0=0 mod 4 fixes c_0 uniquely.
            const unsigned low = static_cast<unsigned>(difference) & 3U;
            if (low == 2) return false;
            initial = low == 3 ? 1 : -int(low);
            carry = initial;
        }
        const Integer total = difference+carry;
        carry = (total > 0) - (total < 0);
        if (total != carry*radix) {
            std::fprintf(stderr, "Inconsistent carry at digit %u\n", unsigned(i));
            return false;
        }
    }
    // Sum T_i B^i = c_L B^L - c_0. The wrap at L negates the carry.
    return carry == -initial;
}
