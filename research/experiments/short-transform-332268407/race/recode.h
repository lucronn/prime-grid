#pragma once

#include <algorithm>
#include <array>
#include <cstdint>
#include <gmpxx.h>
#include <stdexcept>
#include <vector>

// 573 = 469 + 4*26, 599 = 469 + 5*26, and 469 = 1 + 18*26.
// This permits a joint powering at the end of a block.
constexpr unsigned coefficients[] = {0, 1, 469, 573, 599};
constexpr unsigned states = 599;
constexpr unsigned half_states = (states + 1) / 2;

inline Big stage_one(unsigned p, unsigned bound) {
    Big e;
    mpz_primorial_ui(e.get_mpz_t(), bound);
    for (Big q = 2; q*q <= bound; mpz_nextprime(q.get_mpz_t(), q.get_mpz_t())) {
        for (Big power = q*q; power <= bound; power *= q) e *= q;
    }
    return e * (2ul * p);
}

// For target bit b and carry c, choose d so c+d = b + 2*next.
// Matching parity forces d=0. Otherwise the four odd choices cost one
// captured power each. Optimize backward with zero terminal carry. Every
// block is independent, so a checkpoint need not save any pending carry.
inline std::vector<unsigned> recode(const Big& e, unsigned offset, unsigned length) {
    if (!length || length > 8192) throw std::invalid_argument("invalid recoding width");
    std::array<uint16_t, 2 * half_states> cost, next;
    std::vector<uint8_t> best(length * half_states);
    cost.fill(30000);
    cost[0] = 0;
    for (unsigned j = length; j-- > 0;) {
        const unsigned bit = mpz_tstbit(e.get_mpz_t(), offset+j);
        for (unsigned i = 0; i < half_states; ++i) {
            next[2*i + bit] = cost[i];
            const auto successor = [&](unsigned index) {
                return cost[i + (coefficients[index]+1)/2 - bit];
            };
            const auto a = successor(1), b = successor(2);
            const auto c = successor(3), d = successor(4);
            const auto minimum = std::min(std::min(a, b), std::min(c, d));
            next[2*i + 1-bit] = 1 + minimum;
            uint8_t index = 4;
            if (minimum == c) index = 3;
            if (minimum == b) index = 2;
            if (minimum == a) index = 1;
            best[j*half_states+i] = index;
        }
        cost.swap(next);
    }
    // Reconstruct the minimizing digits using the saved winning indices.
    std::vector<unsigned> digits(length);
    unsigned carry = 0, events = 0;
    for (unsigned j = 0; j < length; ++j) {
        const unsigned bit = mpz_tstbit(e.get_mpz_t(), offset+j);
        if ((carry & 1) != bit) {
            digits[j] = best[j*half_states + carry/2];
            ++events;
        }
        carry = (carry + coefficients[digits[j]] - bit) / 2;
    }
    if (carry || events != cost[0]) throw std::runtime_error("invalid recoding");
    return digits;
}

// Input 1..4 = U1, U469, U573, U599. Result is in 1, register 0 is scratch.
// With D = U573*U599, C = U469*D, evaluate U1*C*(C^18*D^4*U599)^26.
// The fold uses nine products and eight squares for all four powers.
template<class Copy, class Multiply, class Square>
void joint_power(Copy copy, Multiply multiply, Square square) {
    multiply(3, 4);
    multiply(2, 3);
    multiply(1, 2);
    copy(0, 2);
    square(0);
    square(0);
    multiply(0, 3);
    square(0);
    multiply(0, 2);
    square(0);
    multiply(0, 4);
    copy(2, 0);
    square(0);
    multiply(0, 2);
    square(0);
    square(0);
    multiply(0, 2);
    square(0);
    multiply(1, 0);
}
