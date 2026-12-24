#pragma once

#include "gfn_family_four_sign_stream.h"

namespace sign_restart {
using namespace sign_stream;

// Both restart formats use 28 bytes per position. Publish a new state
// only after all the checks have passed. Positions and plans are trusted.
struct IntegerCopy {
    std::vector<Stored> digits;
    Words checks;

    static U check(const Stored& x) {
        const uint64_t folded = x[0] ^ x[1] ^ x[2];
        return U(folded) ^ U(folded >> 32);
    }

    void capture(const Vec& state) {
        digits.resize(state.size());
        checks.resize(state.size());
        for (size_t i = 0; i < digits.size(); ++i) {
            digits[i] = save(state[i]);
            checks[i] = check(digits[i]);
        }
    }

    bool restore(Vec& candidate) const {
        Vec restored(digits.size());
        for (size_t i = 0; i < digits.size(); ++i) {
            Stored x = digits[i];
            if (check(x) != checks[i]) return false;
            const bool negative = x[2] >> 63;
            x[2] &= (uint64_t(1) << 63)-1;
            mpz_import(restored[i].get_mpz_t(), 3, -1, sizeof(x[0]), 0, 0, x.data());
            if (negative) restored[i] = -restored[i];
        }
        candidate.swap(restored);
        return true;
    }
};

struct FieldCopy {
    // The first plane checks the six fixed planes. These are unscaled images.
    std::array<Words, 7> planes;
    std::array<Twiddle, 6> inverse;
    std::array<Six, 5> cofactors;
    std::array<int, 5> subtract_v;
    Six levels;

    template<bool scalar>
    explicit FieldCopy(const Stream<scalar>& engine) {
        const auto& radix = engine.label.radix;
        assert((radix.real+2*radix.radical+2)*1024 < engine.v);
        for (int t = 0; t < 6; ++t) {
            const auto& field = engine.mod[5+t];
            const Z cofactor = engine.v/field.q;
            inverse[t] = Twiddle::make(field.inv(cofactor), field.q);
            levels[t] = int(((1ULL << 34)+field.q/2)/field.q);
            for (int h = 0; h < 5; ++h)
                cofactors[h][t] = engine.mod[h].constant(cofactor);
        }
        for (int h = 0; h < 5; ++h)
            subtract_v[h] = engine.mod[h].constant(-engine.v);
    }

    void capture(const Images& data) {
        planes[0] = data[0];
        for (int t = 0; t < 6; ++t) planes[1+t] = data[5+t];
    }

    template<bool scalar>
    bool restore(Stream<scalar>& engine) const {
        Images restored;
        for (int h = 0; h < 5; ++h) restored[h].resize(engine.n);
        for (int t = 0; t < 6; ++t) restored[5+t] = planes[1+t];
        std::vector<uint8_t> parity(engine.n);
        for (int i = 0; i < engine.n; ++i) {
            Six terms;
            U low = 0;
            for (int t = 0; t < 6; ++t) {
                const U q = engine.mod[5+t].q;
                const U x = planes[1+t][i];
                if (x >= q) return false;
                terms[t] = int(inverse[t].multiply(x, q));
                low ^= terms[t];
            }
            const I level = (dot(terms, levels)+(I(1) << 33)) >> 34;
            parity[i] = (low ^ U(level)) & 1;
            for (int h = 0; h < 5; ++h) {
                const I x = dot(terms, cofactors[h])+level*subtract_v[h];
                const auto& field = engine.mod[h];
                restored[h][i] = field.positive(field.offset+x);
            }
            if (restored[0][i] != planes[0][i]) return false;
        }
        engine.images.swap(restored);
        engine.parity.swap(parity);
        return true;
    }
};

// Verify J*rotated - U*packed = (Delta-J)*w. The norm bound makes
// rounding the leading inverse term enough to propose the exact w.
// Only four current and four predecessor coordinates are needed.
inline bool equivalent(const Label& label, int sign, const Z& u,
                       const Vec& packed, const Vec& rotated) {
    const int n = int(packed.size()), j = n/4;
    assert(rotated.size() == packed.size() && n % 4 == 0);
    const auto& radix = label.radix;
    const Z radius = radix.real+2*radix.radical;
    const Z den = norm(radix);
    const Z half = den/2;
    const Z b = sign*radix.radical;
    assert(den > radius && 2*(u+1)*(radius+2)*radius*radius < den*(den-radius));
    Column previous, error, witness;
    Z numerator;
    for (int t = -1; t < j; ++t) {
        if (t == 0) wrap(previous);
        for (int r = 0; r < 4; ++r) {
            const int i = (t < 0 ? j-1 : t)+r*j;
            if (abs(packed[i]) > radius+2 || abs(rotated[i]) > radius+2) return false;
            error[r] = -u*packed[i];
            if (i) error[r] += rotated[i-1];
            else error[r] -= rotated.back();
        }
        const Column shifted = action(error);
        for (int r = 0; r < 4; ++r) {
            numerator = radix.real*error[r]-b*shifted[r]+half;
            mpz_fdiv_q(witness[r].get_mpz_t(), numerator.get_mpz_t(), den.get_mpz_t());
        }
        if (t >= 0) {
            const Column w = action(witness);
            for (int r = 0; r < 4; ++r)
                if (radix.real*witness[r]+b*w[r]-previous[r] != error[r]) return false;
        }
        previous.swap(witness);
    }
    return true;
}

} // namespace sign_restart
