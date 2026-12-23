#pragma once

#include <cstdint>
#include <stdexcept>
#include <vector>

namespace dither_ntt {
namespace detail {

inline uint32_t power(uint32_t x, uint32_t exponent, uint32_t q) {
    uint32_t y = 1;
    while (exponent) {
        if (exponent & 1) y = uint64_t(y)*x % q;
        x = uint64_t(x)*x % q;
        exponent >>= 1;
    }
    return y;
}

inline uint32_t root_of_order(uint32_t n, uint32_t q) {
    for (uint32_t a = 2; a < q; ++a) {
        const uint32_t root = power(a, (q-1)/n, q);
        if (power(root, n/2, q) == q-1) return root;
    }
    throw std::invalid_argument("missing root of the requested order");
}

inline uint32_t add(uint32_t a, uint32_t b, uint32_t q) {
    return a >= q-b ? a-(q-b) : a+b;
}

inline uint32_t subtract(uint32_t a, uint32_t b, uint32_t q) {
    return a >= b ? a-b : a-b+q;
}

struct Twiddle {
    uint32_t value, quotient;

    static Twiddle make(uint32_t x, uint32_t q) {
        return {x, uint32_t((uint64_t(x) << 32)/q)};
    }

    uint32_t multiply(uint32_t x, uint32_t q) const {
        const uint64_t estimate = uint64_t(x)*quotient >> 32;
        const uint64_t r = uint64_t(x)*value-estimate*q;
        return uint32_t(r >= q ? r-q : r);
    }
};

} // namespace detail

// Canonical input and output modulo the prime q. Splitting x into its even
// and odd polynomials E(Y), O(Y), Y=X^2, only needs roots of order n.
// Their transforms occupy adjacent words throughout. The inverse consumes
// the same bit-reversed ordering, restoring natural coefficient order.
inline void square(uint32_t *x, uint32_t q, int log_size) {
    using namespace detail;
    if (!x || log_size < 0 || log_size > 22 || q < 2)
        throw std::invalid_argument("invalid dither square parameters");
    const uint32_t n = 1u << log_size;
    if ((q-1)%n) throw std::invalid_argument("field does not support this length");
    if (n == 1) {
        x[0] = uint64_t(x[0])*x[0] % q;
        return;
    }

    const uint32_t m = n/2;
    const uint32_t root = root_of_order(n, q);
    // w[i] = root^reverse_bits(i, log2(m)). One table uses 8 MiB at n=2^21.
    std::vector<Twiddle> w(m);
    w[0] = Twiddle::make(1, q);
    for (uint32_t groups = 1; groups < m; groups *= 2) {
        const auto factor = Twiddle::make(power(root, m/(2*groups), q), q);
        for (uint32_t j = 0; j < groups; ++j)
            w[groups+j] = Twiddle::make(factor.multiply(w[j].value, q), q);
    }

    for (uint32_t groups = 1; groups < m; groups *= 2) {
        const uint32_t half = m/groups;
        for (uint32_t j = 0; j < groups; ++j) {
            const auto twiddle = w[groups+j];
            uint32_t *p = x+2*half*j;
            for (uint32_t i = 0; i < half; ++i) {
                const uint32_t a = p[i], b = twiddle.multiply(p[i+half], q);
                p[i] = add(a, b, q);
                p[i+half] = subtract(a, b, q);
            }
        }
    }

    // At Y = +/-w the square is (E^2 + Y O^2, 2 E O).
    for (uint32_t j = 0; j < m; ++j) {
        const uint32_t even = x[2*j], odd = x[2*j+1];
        const uint32_t weighted = w[m/2+j/2].multiply(odd, q);
        const uint32_t a = uint64_t(even)*even % q;
        const uint32_t b = uint64_t(odd)*weighted % q;
        const uint32_t c = uint64_t(even)*odd % q;
        x[2*j] = (j&1) || m == 1 ? subtract(a, b, q) : add(a, b, q);
        x[2*j+1] = add(c, c, q);
    }

    for (uint32_t groups = m/2; groups; groups /= 2) {
        const uint32_t half = m/groups;
        for (uint32_t j = 0; j < groups; ++j) {
            // Mirrored twiddles multiply to -1. Reverse the difference
            // to absorb that sign and postpone normalization until the end.
            const auto mirror = w[2*groups-1-j];
            uint32_t *p = x+2*half*j;
            for (uint32_t i = 0; i < half; ++i) {
                const uint32_t a = p[i], b = p[i+half];
                p[i] = add(a, b, q);
                p[i+half] = mirror.multiply(subtract(b, a, q), q);
            }
        }
    }
    const auto inverse = Twiddle::make(q-(q-1)/m, q);
    for (uint32_t i = 0; i < n; ++i) x[i] = inverse.multiply(x[i], q);
}

} // namespace dither_ntt
