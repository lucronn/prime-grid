#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <gmpxx.h>
#include <stdexcept>
#include <vector>

namespace dither_boundary {

inline constexpr std::array<uint32_t, 11> fields = {
    2130706433, 2113929217, 1012924417, 1004535809, 998244353, 985661441,
    975175681, 962592769, 950009857, 943718401, 935329793
};

namespace detail {

// Six primes distinguish every signed digit. The other five check it.
constexpr std::size_t reconstruction = 6;

struct Basis {
    std::array<mpz_class, reconstruction+1> product;
    std::array<uint32_t, reconstruction> inverse;
    std::array<uint32_t, fields.size()> scale, unscale;
    mpz_class half;

    Basis() {
        const mpz_class r2 = mpz_class(1) << 64;
        mpz_class inv;
        product[0] = 1;
        for (std::size_t j = 0; j < fields.size(); ++j) {
            const mpz_class q = fields[j];
            unscale[j] = mpz_fdiv_ui(r2.get_mpz_t(), fields[j]);
            if (!mpz_invert(inv.get_mpz_t(), r2.get_mpz_t(), q.get_mpz_t()))
                throw std::logic_error("invalid boundary scale");
            scale[j] = inv.get_ui();
            if (j < reconstruction) {
                if (!mpz_invert(inv.get_mpz_t(), product[j].get_mpz_t(), q.get_mpz_t()))
                    throw std::logic_error("invalid boundary basis");
                inverse[j] = inv.get_ui();
                product[j+1] = product[j]*q;
            }
        }
        half = product.back() >> 1;
    }
};

inline const Basis& basis() {
    static const Basis table;
    return table;
}

struct Radix {
    mpz_class base, modulus;
    std::vector<mpz_class> powers;

    Radix(uint32_t d, std::size_t n) {
        if (d < 3256033567u || d > 3536515888u)
            throw std::invalid_argument("D outside the doubled grid");
        if (!n || n > (1u << 21) || (n & (n-1)))
            throw std::invalid_argument("expected a power-of-two length through 2^21");
        mpz_ui_pow_ui(base.get_mpz_t(), d, 4);
        base <<= 32;
        modulus = base;
        for (std::size_t length = 1; length < n; length *= 2) {
            powers.push_back(modulus);
            modulus *= modulus;
        }
        ++modulus;
    }
};

inline uint32_t field_word(const mpz_class& digit, std::size_t j, const Basis& table) {
    const uint64_t canonical = mpz_fdiv_ui(digit.get_mpz_t(), fields[j]);
    return canonical*table.scale[j] % fields[j];
}

inline void read_digit(mpz_class& digit, const uint32_t* input, std::size_t n,
                       uint8_t parity, const mpz_class& limit, const Basis& table) {
    // Incremental CRT maintains a nonnegative representative below product[j+1].
    digit = 0;
    for (std::size_t j = 0; j < reconstruction; ++j) {
        const uint32_t q = fields[j];
        const uint32_t word = input[j*n];
        if (word >= q) throw std::invalid_argument("noncanonical boundary field");
        const uint64_t desired = uint64_t(word)*table.unscale[j] % q;
        const uint64_t current = mpz_fdiv_ui(digit.get_mpz_t(), q);
        const uint32_t next = (desired+q-current)*table.inverse[j] % q;
        mpz_addmul_ui(digit.get_mpz_t(), table.product[j].get_mpz_t(), next);
    }
    if (digit > table.half) digit -= table.product.back();
    if (abs(digit) > limit) throw std::invalid_argument("boundary digit outside the carry bound");
    if (parity != mpz_odd_p(digit.get_mpz_t()))
        throw std::invalid_argument("boundary parity mismatch");
    for (std::size_t j = reconstruction; j < fields.size(); ++j) {
        if (input[j*n] != field_word(digit, j, table))
            throw std::invalid_argument("inconsistent boundary field");
    }
}

} // namespace detail

// The digit image is field-major, with n words per field in [0,q).
// Each word represents digit / 2^64 modulo q. The parity is unscaled.
inline mpz_class decode(uint32_t d, std::size_t n, const uint32_t* image,
                        const uint8_t* parity) {
    if (!image || !parity) throw std::invalid_argument("null boundary input");
    const detail::Radix radix(d, n);
    const auto& table = detail::basis();
    const mpz_class limit = radix.base + (radix.base >> 19) + 46000;
    if (table.half < limit) throw std::logic_error("insufficient boundary product");

    // Combine adjacent equal-size subtrees. Each level holds at most one
    // completed lower half and each power of B is constructed just once.
    std::vector<mpz_class> lower(radix.powers.size()+1);
    mpz_class value;
    for (std::size_t i = 0; i < n; ++i) {
        detail::read_digit(value, image+i, n, parity[i], limit, table);
        std::size_t level = 0;
        for (std::size_t blocks = i; blocks & 1; blocks >>= 1) {
            value *= radix.powers[level];
            value += lower[level];
            ++level;
        }
        value.swap(lower[level]);
    }
    value.swap(lower.back());
    mpz_mod(value.get_mpz_t(), value.get_mpz_t(), radix.modulus.get_mpz_t());
    return value;
}

// Freeze the input residue before drawing the table. Use the exact initial
// floor g_i = floor(x_i/B + draws[i]/65536) on the ordinary base-B digits.
inline void encode(const mpz_class& value, uint32_t d, std::size_t n, const uint16_t* draws,
                   uint32_t* output, uint8_t* parity) {
    if (!draws || !output || !parity) throw std::invalid_argument("null boundary buffer");
    const detail::Radix radix(d, n);
    const auto& table = detail::basis();
    mpz_class canonical;
    mpz_mod(canonical.get_mpz_t(), value.get_mpz_t(), radix.modulus.get_mpz_t());
    if (canonical == radix.modulus-1) canonical = -1;
    const mpz_class unit = radix.base >> 16;
    const auto store = [&](std::size_t i, const mpz_class& digit) {
        parity[i] = mpz_odd_p(digit.get_mpz_t());
        for (std::size_t j = 0; j < fields.size(); ++j)
            output[j*n+i] = detail::field_word(digit, j, table);
    };

    // Depth-first balanced divisions visit digits least significant first.
    // Truncating division keeps the exceptional -1 in digit zero.
    std::vector<mpz_class> upper(radix.powers.size());
    mpz_class first, numerator;
    std::size_t i = 0;
    int previous = 0;
    const auto visit = [&](auto& self, mpz_class& x, std::size_t depth) -> void {
        if (depth) {
            auto& high = upper[depth-1];
            mpz_tdiv_qr(high.get_mpz_t(), x.get_mpz_t(), x.get_mpz_t(),
                        radix.powers[depth-1].get_mpz_t());
            self(self, x, depth-1);
            self(self, high, depth-1);
            return;
        }
        numerator = x + unit*draws[i];
        const int outgoing = int(numerator >= radix.base)-int(numerator < 0);
        if (outgoing) x -= outgoing*radix.base;
        if (i == 0) first = x;
        else {
            x += previous;
            store(i, x);
        }
        previous = outgoing;
        ++i;
    };
    visit(visit, canonical, radix.powers.size());
    first -= previous;
    store(0, first);
}

} // namespace dither_boundary
