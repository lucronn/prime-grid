#pragma once

#include "gfn_family_four_sign_radix.h"
#include <limits>

namespace sign_radix {

// Input words have at most 162 bits of magnitude and one sign bit.
using Stored = std::array<mp_limb_t, 3>;
using Images = std::array<std::vector<U>, 11>;
static_assert(GMP_NUMB_BITS == 64);

inline Stored save(const Z& value) {
    const auto size = mpz_size(value.get_mpz_t());
    const auto* limbs = mpz_limbs_read(value.get_mpz_t());
    assert(size <= 3);
    Stored packed{size > 0 ? limbs[0] : 0, size > 1 ? limbs[1] : 0, size > 2 ? limbs[2] : 0};
    assert(packed[2] < (uint64_t(1) << 34));
    if (value < 0) packed[2] |= uint64_t(1) << 63;
    return packed;
}

class Packed {
    using Wide = unsigned __int128;
    static constexpr U mask = (1u << 27)-1;
    Fields fields;
    std::array<Fields, 5> powers;
    std::array<uint64_t, 11> reciprocal;
    std::array<std::array<mp_limb_t, 11>, 5> columns;
    std::array<Z, 13> multiples;
    uint64_t top;

public:
    Fields scales;

    explicit Packed(const Lift& lift) : fields(lift.fields) {
        const Z& q_all = lift.modulus;
        assert(mpz_size(q_all.get_mpz_t()) == 6);
        const Z high = q_all >> 288;
        assert(high > 10000 && high < (Z(1) << 55));
        top = high.get_ui();
        for (size_t i = 0; i < multiples.size(); ++i) multiples[i] = i*q_all;
        for (size_t h = 0; h < fields.size(); ++h) {
            const U q = fields[h];
            assert(q < 1104000000 && (q & 1));
            reciprocal[h] = std::numeric_limits<uint64_t>::max()/q;
            U base = 1;
            for (auto& row : powers) {
                base = (uint64_t(base) << 27) % q;
                row[h] = base;
            }
            const Z cofactor = q_all/q;
            assert(mpz_size(cofactor.get_mpz_t()) <= columns.size());
            scales[h] = dither_ntt::detail::power(residue(cofactor, q), q-2, q);
            assert(residue(cofactor*scales[h], q) == 1);
            for (size_t row = 0; row < columns.size(); ++row)
                columns[row][h] = mpz_getlimbn(cofactor.get_mpz_t(), row);
        }
    }

    void project(const Z& value, Images& out, int i) const {
        const auto [a, b, c] = save(value);
        const uint64_t parts[] = {(a >> 27) & mask, ((a >> 54) | (b << 10)) & mask,
                                  (b >> 17) & mask, ((b >> 44) | (c << 20)) & mask, (c >> 7) & mask};
        for (size_t h = 0; h < fields.size(); ++h) {
            uint64_t sum = a & mask;
            for (size_t j = 0; j < powers.size(); ++j) sum += parts[j]*powers[j][h];
            const U q = fields[h];
            const uint64_t quotient = (Wide(sum)*reciprocal[h]) >> 64;
            U r = sum-quotient*q;
            if (r >= q) r -= q;
            out[h][i] = (c >> 63) && r ? q-r : r;
        }
    }

    void recover(Z& out, const Images& images, int i, bool parity) const {
        Fields v;
        for (size_t h = 0; h < fields.size(); ++h) v[h] = images[h][i];
        auto* words = mpz_limbs_write(out.get_mpz_t(), 6);
        Wide carry = 0;
        for (size_t j = 0; j < columns.size(); ++j) {
            for (size_t h = 0; h < fields.size(); ++h)
                carry += Wide(columns[j][h])*v[h];
            words[j] = mp_limb_t(carry);
            carry >>= 64;
        }
        words[5] = mp_limb_t(carry);
        // For 0 <= sum < 11Q, this quotient differs from sum/Q by
        // less than 12/top before flooring. The low bit fixes the parity.
        const uint64_t head = (words[5] << 32) | (words[4] >> 32);
        unsigned multiple = head/top;
        multiple += (multiple ^ words[0] ^ unsigned(parity)) & 1;
        mpz_limbs_finish(out.get_mpz_t(), 6);
        assert(multiple < multiples.size());
        out -= multiples[multiple];
    }
};

} // namespace sign_radix
