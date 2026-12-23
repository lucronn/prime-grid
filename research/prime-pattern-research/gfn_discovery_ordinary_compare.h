// Host equality for independently rounded digits modulo C^n + 1.
#pragma once

#include <cstdint>
#include "gfn_discovery_ordinary_constants.h"

#if defined(__CUDA_ARCH__)
namespace ordinary_compare {
void check(const unsigned*, const std::uint8_t*, const unsigned*);
}
#else
#include <cstddef>
#include <stdexcept>
#include <gmpxx.h>

namespace ordinary_compare {
namespace detail {
using Big = mpz_class;
static_assert(sizeof(unsigned)==4 && sizeof(long)==8);

inline void require(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

// Each alphabet uses its own CRT basis. A field shared between the two
// images is harmless. The first six planes determine a signed lift uniquely.
struct Lift {
    const unsigned* primes;
    const unsigned* scales;
    Big bound, product = 1, half, cofactors[6];
    unsigned long weights[6];

    Lift(const unsigned* moduli, const unsigned* gains, const Big& limit)
        : primes(moduli), scales(gains), bound(limit) {
        for (int j=0; j<6; ++j) product *= primes[j];
        require(product>2*bound,"CRT capacity");
        half = product/2;
        for (int j=0; j<6; ++j) {
            cofactors[j] = product/primes[j];
            const Big column = cofactors[j]*(scales ? scales[j] : 1u);
            const Big q = primes[j];
            Big inverse;
            require(mpz_invert(inverse.get_mpz_t(),column.get_mpz_t(),q.get_mpz_t()),
                    "noninvertible column");
            weights[j] = inverse.get_ui();
        }
    }

    unsigned residue(unsigned raw, unsigned q) const {
        if (!scales) {
            require(raw<q,"ordinary range");
            return raw;
        }
        const long x = long(raw)-(long(raw>>31)<<32);
        require(-long(q)<x && x<long(q),"compact range");
        return unsigned(x<0 ? x+q : x);
    }

    void read(Big& digit, const unsigned* position, std::size_t n) const {
        digit = 0;
        for (int j=0; j<6; ++j) {
            const unsigned v = residue(position[j*n],primes[j]);
            const auto t = v*weights[j]%primes[j];
            mpz_addmul_ui(digit.get_mpz_t(),cofactors[j].get_mpz_t(),t);
        }
        mpz_mod(digit.get_mpz_t(),digit.get_mpz_t(),product.get_mpz_t());
        if (digit>half) digit -= product;
        require(abs(digit)<=bound,scales ? "compact digit" : "ordinary digit");
        for (int j=0; j<(scales ? 11 : 12); ++j) {
            const unsigned q = primes[j];
            const auto value = mpz_fdiv_ui(digit.get_mpz_t(),q);
            const auto expected = scales ? value*scales[j]%q : value;
            require(residue(position[j*n],q)==expected,
                    scales ? "compact residue" : "ordinary residue");
        }
    }
};

inline bool disjoint(const void* x, std::size_t xsize, const void* y, std::size_t ysize) {
    const auto a = reinterpret_cast<std::uintptr_t>(x);
    const auto b = reinterpret_cast<std::uintptr_t>(y);
    return a<b ? b-a>=xsize : a-b>=ysize;
}

inline void compare(const unsigned* compact, const std::uint8_t* bits,
                    const unsigned* ordinary, std::size_t n) {
    namespace plan = ordinary_constants;
    require(n && n<=plan::length && compact && bits && ordinary,"image shape");
    const auto a = 11*n*sizeof(unsigned), b = 12*n*sizeof(unsigned);
    require(disjoint(compact,a,bits,n) && disjoint(ordinary,b,bits,n) &&
            disjoint(compact,a,ordinary,b),"image overlap");
    const Big base(plan::radix);
    const long d = plan::multiplier;
    require(d>0 && base>2*(d+2),"carry capacity");
    const Lift small(plan::fields,plan::scales,base);
    const Lift wide(plan::primes,nullptr,2*base);
    Big x, z, difference, seed, carry = 0, remainder;
    // For D_i=d*x_i-z_i, equality is equivalent to D_i+u_(i-1)=C*u_i
    // with u_(-1)=-u_(n-1). The largest |u| obeys (C-1)|u| <= (d+2)C.
    // The first remainder uniquely determines the small incoming carry.
    // This also handles the exceptional residue -1, with no radix expansion.
    for (std::size_t i=0; i<n; ++i) {
        small.read(x,compact+i,n);
        require(bits[i]==mpz_odd_p(x.get_mpz_t()),"compact parity");
        wide.read(z,ordinary+i,n);
        difference = d*x-z+carry;
        mpz_fdiv_qr(carry.get_mpz_t(),remainder.get_mpz_t(),
                    difference.get_mpz_t(),base.get_mpz_t());
        if (i==0) {
            seed = -remainder;
            if (2*remainder>base) {
                seed += base;
                ++carry;
            }
            require(abs(seed)<=d+2,"initial carry");
        } else {
            require(remainder==0,"carry equation");
        }
        require(abs(carry)<=d+2,"carry bound");
    }
    require(carry==-seed,"negative wrap");
}
} // namespace detail

inline void check(const unsigned* compact, const std::uint8_t* bits, const unsigned* ordinary) {
    detail::compare(compact,bits,ordinary,ordinary_constants::length);
}
} // namespace ordinary_compare
#endif
