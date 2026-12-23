// A weighted modular square using one shared root table and shift-only local transforms.
#include "grid_gold_transform.hpp"
#include <algorithm>

namespace {
constexpr Word root_two = 4882691093261110209ULL;
constexpr std::size_t full_size = 1u << 24;

// Multiply a field element by 2^k. The exponent is taken modulo 192.
inline Word shift_mod(Word x, unsigned k) {
    k %= 192;
    if (k >= 96) {
        k -= 96;
        x = subtract(0, x);
    }
    if (k >= 64) {
        k -= 64;
        // Write x = a + 2^32 b. Then 2^64 x = (2^32-1)a-b.
        Word a = x & epsilon;
        x = subtract((a << 32)-a, x >> 32);
    }
    if (k == 0) return x;
    Word hi = x >> (64-k), lo = x << k;
    if (lo >= prime) lo -= prime;
    Word a = hi & epsilon;
    return add(subtract(lo, hi >> 32), (a << 32)-a);
}

// gamma = 2^24 + 2^-24, gamma^2 = 2.
inline Word phase(Word x, unsigned exponent) {
    unsigned k = exponent/2;
    if (exponent & 1) return add(shift_mod(x, k+24), shift_mod(x, k+168));
    return shift_mod(x, k);
}

constexpr unsigned reverse6(unsigned v) {
    unsigned out = 0;
    for (int j = 0; j < 6; ++j) out = (out << 1) | ((v >> j) & 1);
    return out;
}

// Forward DIF and inverse DIT. Each short transform stays in one tile.
template<unsigned width, bool inverse>
inline void local(Word* tile, unsigned length) {
    for (unsigned stage = 1; stage < length; stage *= 2) {
        unsigned half = inverse ? stage : length/(2*stage);
        unsigned step = 96/half;
        for (unsigned i = 0; i < length; i += 2*half) {
            for (unsigned j = 0; j < half; ++j) {
                unsigned k = inverse ? 192-step*j : step*j;
                Word* a = tile+(i+j)*width;
                Word* b = a+half*width;
                for (unsigned p = 0; p < width; ++p) {
                    Word x = a[p];
                    Word y = inverse ? shift_mod(b[p], k) : b[p];
                    a[p] = add(x, y);
                    Word d = subtract(x, y);
                    b[p] = inverse ? d : shift_mod(d, k);
                }
            }
        }
    }
}

struct Plan {
    std::size_t size, shift;
    unsigned bits;
    Array roots;

    Plan(std::size_t n, std::size_t s)
        : size(n), shift(s), bits(0), roots(n/32) {
        for (auto m = size; m > 1; m /= 2) ++bits;
        Word lambda = power(root_two, 32*(full_size/n));
        roots[0] = 1;
        for (std::size_t i = 1; i < roots.size(); ++i)
            roots[i] = multiply(roots[i-1], lambda);
    }

    std::size_t gap(std::size_t i) const {
        return (0-i*shift) & (size-1);
    }

    // E is an exponent of lambda with 0 <= E <= 6n. lambda^(n/32) = 2.
    Word twiddle(Word x, std::size_t exponent) const {
        unsigned k = unsigned(exponent >> (bits-5));
        std::size_t index = exponent & (roots.size()-1);
        if (index == 0) return shift_mod(x, k);
        if (index == size/64) return phase(x, 2*k+1);
        return shift_mod(multiply(x, roots[index]), k);
    }

    template<unsigned width, bool inverse, bool outer>
    void pass(Word* values, std::size_t m, std::size_t stride) const {
        Word tile[64*width];
        for (std::size_t start = 0; start < m; start += width) {
            for (unsigned t = 0; t < 64; ++t) {
                unsigned k = reverse6(t);
                for (unsigned p = 0; p < width; ++p) {
                    std::size_t a = start+p;
                    Word x = values[t*m+a];
                    if (inverse) {
                        std::size_t e = outer ? (3+6*k)*a+gap(a)/32 : stride*6*k*a;
                        x = twiddle(x, 6*size-e);
                    } else if (outer) {
                        unsigned correction = (shift & 32) && (t & 1);
                        unsigned h = gap(a) < size/2 ? 3*t+correction : 3*t-correction;
                        x = phase(x, h);
                    }
                    tile[t*width+p] = x;
                }
            }
            local<width, inverse>(tile, 64);
            for (unsigned t = 0; t < 64; ++t) {
                unsigned k = reverse6(t);
                for (unsigned p = 0; p < width; ++p) {
                    std::size_t a = start+p;
                    Word x = tile[t*width+p];
                    if (!inverse) {
                        std::size_t e = outer ? (3+6*k)*a+gap(a)/32 : stride*6*k*a;
                        x = twiddle(x, e);
                    } else if (outer) {
                        unsigned correction = (shift & 32) && (t & 1);
                        unsigned h = gap(a) < size/2 ? 3*t+correction : 3*t-correction;
                        x = phase(x, 384-2*bits-h);
                    }
                    values[t*m+a] = x;
                }
            }
        }
    }

    template<bool outer>
    void square(Word* values, std::size_t length, std::size_t stride) const {
        if (!outer && length <= 64) {
            local<1, false>(values, unsigned(length));
            for (std::size_t i = 0; i < length; ++i)
                values[i] = multiply(values[i], values[i]);
            local<1, true>(values, unsigned(length));
            return;
        }
        std::size_t m = length/64;
        if (m >= 8) pass<8, false, outer>(values, m, stride);
        else pass<1, false, outer>(values, m, stride);
        for (std::size_t i = 0; i < length; i += m)
            square<false>(values+i, m, stride*64);
        if (m >= 8) pass<8, true, outer>(values, m, stride);
        else pass<1, true, outer>(values, m, stride);
    }
};
}

// Same input, lift count and carry convention as shift_square on surviving even columns.
extern "C" int radix64_square(std::size_t n, Digit base, std::size_t s,
                              Digit multiplier, Digit* state) {
    if (!state || n < 64 || n > full_size || (n & (n-1)) ||
        base < 8 || base > 1048568 || (base & 1) || s > n/2 || s%32 ||
        (multiplier != 1 && multiplier != 3)) return -1;
    const Digit bound = base/2+3;
    if (Wide(4)*n*bound*bound >= prime) return -1;
    try {
        Plan plan(n, s);
        Array values(n);
        std::vector<Byte> parity(n/2);
        for (std::size_t i = 0; i < n; ++i) {
            auto gap = plan.gap(i);
            Digit limit = (base << (gap < s))/2+3;
            Digit x = state[i];
            if (x < -limit || x > limit) return -2;
            values[i] = x < 0 ? prime-Word(-x) : Word(x);
            if (gap < n/2) parity[i % (n/2)] ^= Byte(x & 1);
        }
        plan.square<true>(values.data(), n, 1);
        Wide carry = 0;
        int lifted = 0;
        for (std::size_t i = 0; i < n; ++i) {
            Word r = values[i];
            Word bit = (i & 1) ? 0 : parity[i/2];
            bool negative = (r & 1) != bit;
            lifted += negative != (r > prime/2);
            Wide v = negative ? Wide(r)-prime : Wide(r);
            carry = balance(v*multiplier+carry, base << (plan.gap(i) < s), state[i]);
        }
        while (carry < -3 || carry > 3) {
            carry = -carry;
            for (std::size_t i = 0; carry && i < n; ++i)
                carry = balance(carry+state[i], base << (plan.gap(i) < s), state[i]);
        }
        state[0] -= Digit(carry);
        return lifted;
    } catch (const std::bad_alloc&) {
        return -3;
    }
}
