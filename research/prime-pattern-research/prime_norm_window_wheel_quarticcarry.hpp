#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <vector>

namespace quartic_carry {

using Word = std::uint64_t;
using Wide = __uint128_t;
using Signed = __int128_t;
static_assert((Signed(-1) >> 1) == -1, "balanced carries need arithmetic shifts");

// Before the transforms only. The lift bound must include the top terms.
inline void absorb_top(std::vector<std::int64_t>& data, int top, int t, int v) {
    if (data.empty() || data.size()%4 || top < -2 || top > 2 ||
        (t != 1 && t != -1) || v < -255 || v > 255)
        throw std::invalid_argument("invalid top reduction");
    const auto n = data.size()/4;
    data[0] -= top;
    data[2*n] -= top*v;
    data[3*n] -= top*t;
}

// The ith limb starts at ceil(i*a/n). Each block restarts the same schedule.
struct Schedule {
    std::size_t n, increment, remainder;
    unsigned width;

    Schedule(std::size_t count, unsigned a)
        : n(count), increment(a%n), remainder(n-1), width(unsigned(a/n)) {}

    unsigned next() {
        remainder += increment;
        bool extra = remainder >= n;
        if (extra) remainder -= n;
        return width + extra;
    }
};

struct Radix {
    unsigned bits;
    std::int64_t half;
    Word mask;

    explicit Radix(unsigned width)
        : bits(width), half(std::int64_t(1) << (bits-1)), mask((Word(1) << bits)-1) {}

    Signed balance(Signed value, std::int64_t& digit) const {
        Signed biased = value + half;
        digit = std::int64_t(Word(biased) & mask) - half;
        return biased >> bits;
    }
};

// For p < q compute p^(-1) mod q once per square.
inline Word inverse(Word p, Word q) {
    Signed last = 0, current = 1;
    Word a = q, b = p;
    while (b) {
        Signed next = last - (a/b)*current;
        Word remainder = a%b;
        last = current;
        current = next;
        a = b;
        b = remainder;
    }
    if (a != 1) throw std::invalid_argument("noncoprime CRT moduli");
    return Word(last < 0 ? last+q : last);
}

struct Lift {
    Word p, q, multiplier, cancellation;
    Wide product;

    Lift(Word small, Word large) : p(small), q(large), product(Wide(p)*q) {
        multiplier = Word((Wide(inverse(p, q)) << 64) % q);
        Word reciprocal = 1;
        for (int bits = 1; bits < 64; bits *= 2) reciprocal *= 2-q*reciprocal;
        cancellation = multiplier*reciprocal;
    }

    Signed finish(Word rp, Word rq, Word parity, Signed correction, int scale,
                  Signed carry, const Radix& radix, std::int64_t& digit) const {
        // Subtractive Montgomery multiplication by p^(-1) mod q.
        Word delta = rq-rp + (rq < rp ? q : 0);
        Word high = Word((Wide(delta)*multiplier) >> 64);
        Word cancel = Word((Wide(delta*cancellation)*q) >> 64);
        Word quotient = high-cancel + (high < cancel ? q : 0);
        Wide lifted = Wide(p)*quotient + rp;

        // Exactly one of u and u-pq has the requested parity. Its signed
        // magnitude can exceed 127 bits, so split before applying scale.
        bool negative = (Word(lifted)^parity) & 1;
        if (negative) lifted -= product;
        Signed upper = Signed(lifted >> radix.bits);
        if (negative) upper -= Signed(1) << (128-radix.bits);
        Signed lower = Word(lifted) & radix.mask;
        return scale*upper + radix.balance(scale*(lower+correction)+carry, digit);
    }
};

// A diagonal at k contributes iff k and ceil(k*a/n) are both even.
// All other terms in the raw square occur in symmetric pairs.
inline std::array<Word, 4> parities(const std::vector<std::int64_t>& data,
                                    std::size_t i, std::size_t n, unsigned e, unsigned a,
                                    int v = 1) {
    Word d0 = 0, d2 = 0, d4 = 0, d6 = 0;
    Word d1 = 0, d3 = 0, d5 = 0, d7 = 0;
    if (((i|e) & 1) == 0) {
        std::size_t j = i/2;
        d0 = data[j];
        d2 = data[j+n];
        d4 = data[j+2*n];
        d6 = data[j+3*n];
    }
    if ((((i^n)|(e^a)) & 1) == 0) {
        std::size_t j = (i+n)/2;
        d1 = data[j];
        d3 = data[j+n];
        d5 = data[j+2*n];
        d7 = data[j+3*n];
    }
    // t is odd. Only bit zero is consumed by Lift::finish.
    if (!(v & 1))
        return {d2^d6^d7, d3^d7^d0, d4^d0^d1, d5^d1^d6^d7};
    Word common = d0^d6^d7;
    return {d2^common, d3^d7^d0^d1, d4^d1^common, d5^d1^d6};
}

// Adjacent bytes describe adjacent even sites. Each bit is one source diagonal.
inline void pack_diagonals(const std::vector<std::int64_t>& data,
                           std::vector<std::uint8_t>& packed) {
    if (data.size()%8) throw std::invalid_argument("packing needs even block length");
    const auto half = data.size()/8;
    packed.resize(half);
    for (std::size_t j = 0; j < half; ++j) {
        unsigned bits = 0;
        for (unsigned k = 0; k < 8; ++k)
            bits |= unsigned(data[j+k*half] & 1) << k;
        packed[j] = std::uint8_t(bits);
    }
}

inline std::array<Word, 4> packed_parities(const std::vector<std::uint8_t>& packed,
                                          std::size_t i, unsigned e, int a, int v) {
    if (i & 1) return {};
    unsigned mask = (e & 1) ? 0 : 0x55;
    if (!((e^a) & 1)) mask |= 0xaa;
    unsigned b = packed[i/2] & mask;
    // Only bit zero of each expression is consumed by the lift.
    if (!(v & 1))
        return {(b>>2)^(b>>6)^(b>>7), (b>>3)^(b>>7)^b,
                (b>>4)^b^(b>>1), (b>>5)^(b>>1)^(b>>6)^(b>>7)};
    unsigned common = b^(b>>6)^(b>>7);
    return {(b>>2)^common, (b>>3)^(b>>7)^b^(b>>1),
            (b>>4)^(b>>1)^common, (b>>5)^(b>>1)^(b>>6)};
}

// Add an incoming carry to an already balanced interval. The interval
// begins at a block boundary, and the unvisited suffix needs no writes.
inline Signed propagate(std::vector<std::int64_t>& digits, std::size_t begin,
                        std::size_t end, Signed carry, Schedule schedule) {
    for (std::size_t i = begin; carry && i < end; ++i) {
        Radix radix(schedule.next());
        carry = radix.balance(digits[i]+carry, digits[i]);
    }
    return carry;
}

} // namespace quartic_carry

// r0,r1 contain canonical residues of the four native rows after division
// by X^2. The caller certifies |row| < p0*p1 before the top correction.
// Return the signed X^4 trit, writing the balanced body to out.
inline int finish_square(const std::vector<std::int64_t>& data, int top,
                         const std::vector<std::uint64_t>& r0,
                         const std::vector<std::uint64_t>& r1,
                         std::uint64_t p0, std::uint64_t p1, int a, int t, int v,
                         int scale, std::vector<std::int64_t>& out,
                         const std::vector<std::uint8_t>* packed = nullptr) {
    using namespace quartic_carry;
    const std::size_t n = data.size()/4;
    if (!n || data.size()%4 || data.size() != r0.size() || r0.size() != r1.size() ||
        (packed && (n%2 || packed->size() != n/2)) ||
        a <= 0 || std::size_t(a)/n < 4 || std::size_t(a) > 62*n ||
        p0 < 3 || p1 < 3 || !(p0 & p1 & 1) || (t != 1 && t != -1) ||
        v < -255 || v > 255 || top < -2 || top > 2 ||
        (scale != 1 && scale != 3 && scale != 6))
        throw std::invalid_argument("invalid quartic square parameters");

    const auto& small = p0 < p1 ? r0 : r1;
    const auto& large = p0 < p1 ? r1 : r0;
    const Lift lift(p0 < p1 ? p0 : p1, p0 < p1 ? p1 : p0);
    std::vector<std::int64_t> scratch;
    auto& digits = &out == &data ? scratch : out;
    digits.resize(data.size());
    const Schedule initial(n, a);
    Schedule schedule = initial;
    unsigned e = 0;
    std::array<Signed, 4> carry{};
    for (std::size_t i = 0; i < n; ++i) {
        Radix radix(schedule.next());
        auto parity = packed ? packed_parities(*packed, i, e, a, v) : parities(data, i, n, e, a, v);
        e += radix.bits;
        std::array<Signed, 4> correction{};
        if (top) {
            // Reduce 2*top*X^2*body + top^2*X^6 modulo X^4+tX^3+vX^2+1.
            Signed b0 = data[i], b1 = data[i+n], b2 = data[i+2*n], b3 = data[i+3*n];
            Signed common = t*b3-b2;
            correction = {2*top*common, -2*top*b3,
                          2*top*(b0+v*common), 2*top*(b1+t*common-v*b3)};
            if (i == 0) {
                int square = top*top;
                correction[0] += square*(v-1);
                correction[1] += square*t;
                correction[2] += square*(v*v-v-1);
                correction[3] += square*t*(2*v-1);
            }
        }
        for (std::size_t block = 0; block < 4; ++block) {
            std::size_t j = i+block*n;
            carry[block] = lift.finish(small[j], large[j], parity[block],
                                       correction[block], scale, carry[block],
                                       radix, digits[j]);
        }
    }

    // Join the four independent carries in low-to-high order.
    for (std::size_t b = 1; b < 4; ++b)
        carry[b] += propagate(digits, b*n, (b+1)*n, carry[b-1], initial);
    Signed high = carry[3];
    constexpr Signed limit = Signed(1) << 118;
    if (high <= -limit || high >= limit) throw std::overflow_error("quartic carry bound");
    Signed z = propagate(digits, 0, 2*n, -high, initial);
    z = propagate(digits, 2*n, 3*n, z-v*high, initial);
    z = propagate(digits, 3*n, 4*n, z-t*high, initial);
    if (z < -1 || z > 1) throw std::overflow_error("quartic trit bound");
    if (&out == &data) out.swap(scratch);
    return int(z);
}
