#pragma once

#include <cassert>
#include <cstddef>
#include <cstdint>

namespace grid_phi10_shift49 {

// B = d * 2^49. Each digit represents lo + 2^49 hi, with |lo| <= 2^48.
// For the two centered digits the represented integer lies in [-B/2, B/2).
struct Digit {
    int64_t lo;
    int32_t hi;
};

struct Parts {
    Digit first, second;
    int32_t third;
};

struct Params {
    uint32_t d, reciprocal;
    int64_t half_bit, bias98, bias125;
};

constexpr Params make_params(uint32_t d) {
    assert(d >= 1234208654u && d <= 1267207312u);
    const int64_t square = int64_t(d) * d;
    // Bias C = B/2 + B^2/2 + 2^24 B^2. Its bits at 48 and 97
    // both depend on d mod 2. Carry the wide column at 98 into 125.
    return {d, uint32_t((uint64_t(1) << 62) / d), int64_t(d & 1) << 23,
            (square >> 1) + ((square & 7) << 24), square >> 3};
}

inline uint32_t mulhi(uint32_t a, uint32_t b) {
    return uint32_t((uint64_t(a) * b) >> 32);
}

// Divide n = r*2^bits+x by d, replacing r by the remainder. Using
// floor(n/2^30) and floor(2^62/d) underestimates n/d by less than
// 2^30/d + d*2^(bits-62) < 0.944. Thus n-q*d < 2*d < 2^32,
// and unsigned wrap in the residual expression preserves its exact value.
template<unsigned bits>
inline uint32_t divide(uint32_t& r, uint32_t x, const Params& p) {
    static_assert(bits > 0 && bits <= 28);
    assert(r < p.d && x < (1u << bits));
    const uint32_t q = mulhi(r >> (30-bits), p.reciprocal);
    const uint32_t residual = (r << bits) + x - q*p.d;
    const uint32_t adjust = residual >= p.d;
    r = residual - adjust*p.d;
    return q + adjust;
}

// As in phi10/cuda/packed_carry.cuh, convert an input 5*c/128 mod q
// to t = c/(Q/q) mod q. Here Q is the product of the six field primes.
// scale = 2^32 * 128 / (5*(Q/q)) mod q, and q^(-1) = 2-q mod 2^32.
template<uint32_t q, uint32_t scale>
inline uint32_t weight(uint32_t x) {
    assert(x < q);
    const uint32_t t = x*scale*(2u-q);
    const uint32_t diff = mulhi(x, scale) - mulhi(t, q);
    return diff < q ? diff : diff+q;
}

// Floor division by a power of two, including negative signed columns.
template<unsigned bits>
inline int64_t shift(int64_t x) {
    return x >= 0 ? x >> bits : -1 - ((-1-x) >> bits);
}

inline Digit centered(int64_t lo, uint32_t hi, uint32_t d) {
    lo -= int64_t(d & 1) << 48;
    const int32_t adjust = lo >= (int64_t(1) << 48);
    return {lo - (int64_t(adjust) << 49), int32_t(hi) - int32_t(d >> 1) + adjust};
}

// Input src[i*stride] = 5*c/128 in field i. For |c| <= packed.bound(B,2^20)
// return a,b,h with multiplier*c = a + b*B + h*B^2.
template<unsigned multiplier>
inline Parts split(const uint32_t* src, const Params& p, std::size_t stride = 1) {
    static_assert(multiplier == 1 || multiplier == 11);
    const int64_t t0 = weight<907018241, 58076332>(src[0]);
    const int64_t t1 = weight<938475521, 824874845>(src[stride]);
    const int64_t t2 = weight<943718401, 500748536>(src[2*stride]);
    const int64_t t3 = weight<975175681, 236905538>(src[3*stride]);
    const int64_t t4 = weight<985661441, 618943714>(src[4*stride]);
    const int64_t t5 = weight<1053818881, 58510199>(src[5*stride]);
    const auto column = [=](int64_t a, int64_t b, int64_t c,
                            int64_t d, int64_t e, int64_t f) {
        return t0*a + t1*b + t2*c + t3*d + t4*e + t5*f;
    };

    // Columns of Q/q_i and Q start at bits 0,25,49,74,98,125.
    // At bit 165 the two truncations perturb the ratio by <0.001.
    // Since |c| < 0.473 Q, rounding recovers the exact multiple of Q.
    const int64_t top = column(21090774,20383820,20270577,19616687,19407999,18152755);
    const int64_t h = (uint32_t(top >> 40)+8699u)/17398u;
    const int64_t x0 = multiplier*(column(31457281,1,28311553,30408705,19922945,18874369)
                                   - h*32505857);
    const int64_t x1 = multiplier*(column(10322065,7110801,15106192,13598863,3833999,7831693)
                                   - h*6062252) + p.half_bit + shift<25>(x0);
    const int64_t x2 = multiplier*(column(14021254,22253993,13838724,33282219,780388,6729372)
                                   - h*7924056) + (p.d >> 1) + shift<24>(x1);
    const int64_t x3 = multiplier*(column(7127043,700879,70672,9222856,5650762,1779688)
                                   - h*3408842) + p.half_bit + shift<25>(x2);
    const int64_t x4 = multiplier*(column(8435378,99731739,39541456,94640776,72244654,105793730)
                                   - h*110625643) + p.bias98 + shift<24>(x3);
    const int64_t x5 = multiplier*(top - h*19129716791813239LL) + p.bias125 + shift<27>(x4);

    // X = multiplier*c+C is positive and below d*2^153. Divide X>>49
    // by d to get the low quotient chunks q1,q0 and the high part q3,q2.
    // Dividing just that high part by d gives the third digit before debiasing.
    constexpr uint32_t mask24 = (1u << 24)-1, mask25 = (1u << 25)-1;
    assert(x5 >= 0 && (x5 >> 28) < p.d);
    uint32_t r = uint32_t(x5 >> 28);
    uint32_t s = divide<28>(r, uint32_t(x5) & ((1u << 28)-1), p);
    const uint32_t q2 = divide<27>(r, uint32_t(x4) & ((1u << 27)-1), p);
    const uint32_t q1 = divide<24>(r, uint32_t(x3) & mask24, p);
    const uint32_t q0 = divide<25>(r, uint32_t(x2) & mask25, p);
    const uint32_t last = divide<27>(s, q2, p);
    const int64_t first = (int64_t(uint32_t(x1) & mask24) << 25) + (uint32_t(x0) & mask25);
    const int64_t second = (int64_t(q1) << 25) + q0;
    return {centered(first, r, p.d), centered(second, s, p.d), int32_t(last) - (1 << 24)};
}

} // namespace grid_phi10_shift49
