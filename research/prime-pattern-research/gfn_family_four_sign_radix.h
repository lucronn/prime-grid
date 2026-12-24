#pragma once

#include "gfn_dither_ntt.h"
#include <gmpxx.h>
#include <array>
#include <cassert>
#include <vector>

namespace sign_radix {
using Z = mpz_class;
using Vec = std::vector<Z>;
using U = uint32_t;
using Fields = std::array<U, 11>;

struct Element {
    Z real, radical;
};

inline Element product(const Element& a, const Element& b) {
    return {a.real*b.real+2*a.radical*b.radical, a.real*b.radical+a.radical*b.real};
}

inline Element repeated_square(Element value, int exponent) {
    assert(exponent > 0 && !(exponent & (exponent-1)));
    for (; exponent > 1; exponent /= 2)
        value = product(value, value);
    return value;
}

inline Z norm(const Element& v) {
    return v.real*v.real-2*v.radical*v.radical;
}

struct Label {
    int x, y, k;
    Element radix, weight{1, 0}, seed{1, 0};

    Label(int x, int y, int k) : x(x), y(y), k(k), radix(repeated_square({x, y}, 8)) {
        for (int i = 0; i < k; ++i) {
            weight = product(weight, {-1, 1});
            seed = product(seed, {1, 1});
        }
        Element check = product(weight, seed);
        assert(check.real == 1 && check.radical == 0 && norm(radix) > 0);
    }
};

// Return W f where W=J^j-J^(3j), at one position, including the negative wrap.
inline void root(Z& out, const Vec& f, int i, int j) {
    const Z& a = f[i >= j ? i-j : i+3*j];
    const Z& b = f[i >= 3*j ? i-3*j : i+j];
    if (i < j)
        out = b-a;
    else if (i < 3*j)
        out = a+b;
    else
        out = a-b;
}

inline U residue(const Z& a, U q) {
    return U(mpz_fdiv_ui(a.get_mpz_t(), q));
}

inline bool odd(const Z& a) {
    return mpz_odd_p(a.get_mpz_t());
}

struct Lift {
    Fields fields;
    Z modulus = 1;
    std::array<Z, 11> idempotent;
    int bits;
    Z limit;

    Lift(const Fields& primes, bool coupled) : fields(primes) {
        for (U q : fields) modulus *= q;
        for (size_t i = 0; i < fields.size(); ++i) {
            const U q = fields[i];
            Z cofactor = modulus / q;
            U scale = residue(cofactor, q);
            if (coupled) scale = (2ULL*scale)%q;
            idempotent[i] = cofactor*dither_ntt::detail::power(scale, q-2, q);
            assert(residue(idempotent[i]*(coupled ? 2 : 1), q) == 1);
        }
        bits = int(mpz_sizeinbase(modulus.get_mpz_t(), 2))+24;
        limit = (995*modulus-1)/1000;
    }
};

// The reciprocal projection uses the same four fixed-point constants on both paths.
struct Reciprocal {
    Z first, root_first, second, root_second;

    Reciprocal(const Element& radix, int bits) {
        Z den = norm(radix);
        auto nearest = [bits](const Z& value, const Z& divisor) -> Z {
            Z shifted = (value << bits)+divisor/2;
            Z result;
            mpz_fdiv_q(result.get_mpz_t(), shifted.get_mpz_t(), divisor.get_mpz_t());
            assert(2*abs(result*divisor-(value << bits)) <= divisor);
            return result;
        };
        first = nearest(radix.real, den);
        root_first = nearest(-radix.radical, den);
        Element twice = product(radix, radix);
        second = nearest(twice.real, den*den);
        root_second = nearest(-twice.radical, den*den);
    }
};

} // namespace sign_radix
