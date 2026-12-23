#pragma once

// Integer reference for the two primary planes. The packed row layout follows
// mersenne_radix_oracle.hpp, with the order-2^20 roots from mersenne_radix_plan.hpp.
#include <array>
#include <bit>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

namespace native_primary {

template<unsigned Bits>
using Word = std::conditional_t<Bits == 31, unsigned, unsigned long long>;

namespace detail {

template<unsigned Bits, unsigned N, unsigned Exponent>
struct Plan {
    static_assert(Bits == 31 || Bits == 61);
    static constexpr unsigned length = N / 10;
    static_assert(N == length*10 && std::has_single_bit(length));
    static_assert(length >= 2 && length <= (1u << 20));
    using Scalar = Word<Bits>;
    using Wide = std::conditional_t<Bits == 31, unsigned long long, __uint128_t>;
    static constexpr Scalar prime = (Scalar(1) << Bits) - 1;

    static Scalar reduce(Scalar x) {
        return x >= prime ? x-prime : x;
    }

    static Scalar product(Wide x) {
        // x < 2*prime^2. For M31 the first fold can exceed 32 bits.
        unsigned long long sum = (x & prime) + (x >> Bits);
        return reduce((sum & prime) + (sum >> Bits));
    }

    struct Pair {
        Scalar a, b;

        Pair conjugate() const { return {a, reduce(prime-b)}; }

        friend Pair operator+(Pair x, Pair y) {
            return {reduce(x.a+y.a), reduce(x.b+y.b)};
        }
        friend Pair operator-(Pair x, Pair y) {
            return {reduce(x.a+prime-y.a), reduce(x.b+prime-y.b)};
        }
        friend Pair operator*(Pair x, Pair y) {
            const Wide a = x.a, b = x.b;
            return {product(a*y.a+b*(prime-y.b)), product(a*y.b+b*y.a)};
        }
    };

    std::vector<Pair> powers;

    Plan() : powers(length/2+1) {
        Pair root;
        if constexpr (Bits == 31) root = {1435262842, 1547865124};
        else root = {2012373484684548776ull, 1762625266934443452ull};
        for (unsigned order = 1u << 20; order > length; order /= 2) root = root*root;
        powers[0] = {1, 0};
        for (unsigned k = 1; k <= length/2; ++k) powers[k] = powers[k-1]*root;
        if (powers.back().a != prime-1 || powers.back().b != 0 ||
            (root*root.conjugate()).a != 1) {
            throw std::logic_error("invalid binary row root");
        }
    }

    // Pair j maps to (j mod 5, j mod length) in the two cyclic dimensions.
    static unsigned address(unsigned j) {
        return j%5 * length + j%length;
    }

    static unsigned shift(unsigned i) {
        // e_i = ceil(i*p/N), F_i = N*e_i-i*p. The weight is 2^(F_i/N)
        // with the division performed modulo the multiplicative order of 2.
        constexpr unsigned inverse = [] {
            unsigned t = 1;
            while ((t*N)%Bits != 1) ++t;
            return t;
        }();
        const unsigned phase = (N - 1ull*i*Exponent % N) % N;
        return phase*inverse % Bits;
    }

    static Scalar rotate(Scalar x, unsigned amount) {
        return ((x << amount) & prime) | (x >> (Bits-amount));
    }

    static Scalar weight(long long x, unsigned i) {
        const long long residue = x % static_cast<long long>(prime);
        return rotate(residue < 0 ? residue + static_cast<long long>(prime) : residue, shift(i));
    }

    void rows(std::vector<Pair>& data, bool inverse) const {
        for (unsigned r = 0; r < 5; ++r) {
            Pair* row = data.data() + r*length;
            for (unsigned j = 1, rev = 0; j < length; ++j) {
                unsigned bit = length >> 1;
                while (rev & bit) {
                    rev ^= bit;
                    bit >>= 1;
                }
                rev ^= bit;
                if (j < rev) std::swap(row[j], row[rev]);
            }
            for (unsigned span = 1; span < length; span *= 2) {
                const unsigned stride = length/(2*span);
                for (unsigned start = 0; start < length; start += 2*span) {
                    for (unsigned j = 0; j < span; ++j) {
                        const Pair phase = powers[j*stride];
                        const Pair left = row[start+j];
                        const Pair right = row[start+j+span] * (inverse ? phase.conjugate() : phase);
                        row[start+j] = left + right;
                        row[start+j+span] = left - right;
                    }
                }
            }
        }
    }

    std::vector<Pair> forward(const long long* digits) const {
        std::vector<Pair> data(N/2);
        for (unsigned j = 0; j < N/2; ++j) {
            data[address(j)] = {weight(digits[2*j], 2*j), weight(digits[2*j+1], 2*j+1)};
        }
        rows(data, false);
        return data;
    }

    static Scalar half(Scalar x) {
        return (x + (x & 1)*prime) >> 1;
    }

    static Pair odd(Pair x, Pair partner) {
        // X(k) = A(k) + i B(k), so B(k) = (X(k) - conj(X(-k))) / (2i).
        const Pair diff = x - partner.conjugate();
        return {half(diff.b), reduce(prime-half(diff.a))};
    }

    static void multiply(Pair* x, const Pair* y, unsigned k, Pair phase) {
        const unsigned reverse = (length-k) % length;
        std::array<Pair,5> odd_x, odd_y;
        for (unsigned r = 0; r < 5; ++r) {
            const unsigned base = r*length;
            odd_x[r] = odd(x[base+k], x[base+reverse]);
            odd_y[r] = odd(y[base+k], y[base+reverse]);
        }
        // The packed product contributes -BD. Replace it by BD advanced
        // one pair in both cyclic dimensions. BD(-k) = conj(BD(k)).
        std::array<Pair,5> plus{}, minus{}, bd{};
        for (unsigned r = 0; r < 5; ++r) {
            for (unsigned s = 0; s < 5; ++s) {
                const unsigned t = (r+5-s)%5;
                plus[r] = plus[r] + x[s*length+k]*y[t*length+k];
                minus[r] = minus[r] + x[s*length+reverse]*y[t*length+reverse];
                bd[r] = bd[r] + odd_x[s]*odd_y[t];
            }
        }
        for (unsigned r = 0; r < 5; ++r) {
            const Pair correction = bd[r] + phase*bd[(r+4)%5];
            x[r*length+k] = plus[r] + correction;
            if (k != reverse) x[r*length+reverse] = minus[r] + correction.conjugate();
        }
    }

    void run(const long long* x, const long long* y, Scalar* output) const {
        auto first = forward(x);
        {
            const auto second = x == y ? std::vector<Pair>{} : forward(y);
            const Pair* right = x == y ? first.data() : second.data();
            for (unsigned k = 0; k <= length/2; ++k) {
                multiply(first.data(), right, k, powers[k]);
            }
        }
        rows(first, true);
        // Combine the inverse row normalization and inverse digit weight.
        constexpr unsigned log_length = std::countr_zero(length);
        for (unsigned j = 0; j < N/2; ++j) {
            const Pair z = first[address(j)];
            output[2*j] = rotate(z.a, Bits - (log_length + shift(2*j))%Bits);
            output[2*j+1] = rotate(z.b, Bits - (log_length + shift(2*j+1))%Bits);
        }
    }
};

}  // namespace detail

// Inputs and canonical outputs are in logical digit order. Passing the same
// input pointer twice performs a square with a single forward transform.
template<unsigned Bits, unsigned N = 10u << 20, unsigned Exponent = 371326717>
void transform(const long long* x, const long long* y, Word<Bits>* output) {
    detail::Plan<Bits, N, Exponent>{}.run(x, y, output);
}

}  // namespace native_primary
