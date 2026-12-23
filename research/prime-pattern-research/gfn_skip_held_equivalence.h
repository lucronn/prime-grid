// Appended to the host quartet_lazy_validate.cpp by gfn_skip_held_equivalence.py.
#include <gmpxx.h>

bool verify_scaled_equivalent(const uint32_t* scaled_wide, const uint32_t* ordinary_lazy,
                              const uint8_t* ordinary_parity) {
    using namespace quartet_equivalence;
    if (!scaled_wide || !ordinary_lazy || !ordinary_parity) return false;
    static_assert(length >= 3 && (length & 1) == 0);
    static_assert(radix > (Integer(1) << 79) && radix < (Integer(1) << 80));
    static_assert(lazy.bound == radix/2 + (1UL << 24) + 1);

    const auto assign = [](mpz_class& result, Integer value) {
        // All decoded magnitudes fit in 81 bits, including the negative extreme.
        const Integer magnitude = value < 0 ? -value : value;
        mpz_import(result.get_mpz_t(), 1, 1, sizeof(magnitude), 0, 0, &magnitude);
        if (value < 0) result = -result;
    };
    const mpz_class scale("HELD_SCALE");
    mpz_class base, ordinary, difference, initial, carry, remainder;
    assign(base, radix);
    const auto read = [&](uint64_t i) {
        Integer x, y;
        if (!decode<original>(scaled_wide+i, y) || !decode<lazy>(ordinary_lazy+i, x)
            || ordinary_parity[i] != (uint32_t(x) & 1u)) return false;
        // The signed export adds its previous carry to the even digit only.
        const int halo = (i & 1) ? 0 : 1;
        if (y < -radix/2-halo || y >= radix/2+halo) return false;
        assign(ordinary, x);
        assign(difference, y);
        mpz_submul(difference.get_mpz_t(), scale.get_mpz_t(), ordinary.get_mpz_t());
        return true;
    };

    // d_i = y_i - S*x_i.  A valid wrap has |c_0| < 2*S < B^3/2,
    // so the first three digits determine it without a full-size product.
    for (int i = 2; i >= 0; --i) {
        if (!read(i)) return false;
        initial *= base;
        initial -= difference;
    }
    const mpz_class cube = base*base*base;
    mpz_mod(initial.get_mpz_t(), initial.get_mpz_t(), cube.get_mpz_t());
    if (2*initial >= cube) initial -= cube;
    carry = initial;
    for (uint64_t i = 0; i < length; ++i) {
        if (!read(i)) return false;
        difference += carry;
        mpz_tdiv_qr(carry.get_mpz_t(), remainder.get_mpz_t(),
                    difference.get_mpz_t(), base.get_mpz_t());
        if (remainder != 0) return false;
    }
    // B*c_{i+1}=d_i+c_i telescopes to Y-S*X = c_L*B^L-c_0.
    return carry == -initial;
}
