#pragma once

#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <utility>
#include <vector>

namespace oracle {

struct Pair {
    std::uint32_t a, b;
    bool operator==(const Pair&) const = default;
};

namespace detail {

#if defined(MERSENNE_AUXILIARY_M19)
constexpr std::uint32_t p = (1u << 19) - 1;
#else
constexpr std::uint32_t p = (1u << 31) - 1;
#endif

inline std::uint32_t reduce(std::uint32_t x) {
    return x >= p ? x - p : x;
}

inline Pair add(Pair x, Pair y) {
    return {reduce(x.a + y.a), reduce(x.b + y.b)};
}

inline Pair sub(Pair x, Pair y) {
    return {reduce(x.a + p - y.a), reduce(x.b + p - y.b)};
}

inline Pair conjugate(Pair x) {
    return {x.a, reduce(p - x.b)};
}

inline Pair half(Pair x) {
    return {(x.a + (x.a & 1u) * p) >> 1, (x.b + (x.b & 1u) * p) >> 1};
}

inline Pair mul(Pair x, Pair y) {
    // Both numerators lie in [0, 2 p^2) for canonical residues.
    const std::uint64_t a = x.a, b = x.b;
    constexpr std::uint64_t bias = std::uint64_t(p) * p;
    return {std::uint32_t((a * y.a + bias - b * y.b) % p),
            std::uint32_t((a * y.b + b * y.a) % p)};
}

inline void transform(Pair* row, unsigned length, const std::vector<Pair>& powers,
                      bool inverse) {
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
        const unsigned stride = length / (2 * span);
        for (unsigned start = 0; start < length; start += 2 * span) {
            for (unsigned j = 0; j < span; ++j) {
                const Pair phase = powers[j * stride];
                const Pair left = row[start + j];
                const Pair right = mul(row[start + j + span], inverse ? conjugate(phase) : phase);
                row[start + j] = add(left, right);
                row[start + j + span] = sub(left, right);
            }
        }
    }
    if (inverse) {
        const Pair scale{(p + 1) / length, 0};  // length divides p + 1.
        for (unsigned j = 0; j < length; ++j) row[j] = mul(row[j], scale);
    }
}

// Direct cyclic sums across the small odd dimension keep this independent
// of any radix-specific splitting, evaluation or reconstruction.
template<unsigned Radix>
inline void square_rows(Pair* data, unsigned length, const std::vector<Pair>& powers) {
    for (unsigned k = 0; k <= length / 2; ++k) {
        const unsigned partner = (length - k) % length;
        std::array<Pair, Radix> even, odd;
        for (unsigned r = 0; r < Radix; ++r) {
            const Pair* row = data + std::size_t(r) * length;
            const Pair reflected = conjugate(row[partner]);
            even[r] = half(add(row[k], reflected));
            const Pair i_odd = half(sub(row[k], reflected));
            odd[r] = {i_odd.b, reduce(p - i_odd.a)};
        }
        for (unsigned r = 0; r < Radix; ++r) {
            Pair aa{}, ab{}, bb{};
            for (unsigned s = 0; s < Radix; ++s) {
                const unsigned t = (r + Radix - s) % Radix;
                aa = add(aa, mul(even[s], even[t]));
                ab = add(ab, mul(even[s], odd[t]));
                // Odd times odd advances one packed digit in both dimensions.
                bb = add(bb, mul(odd[s], odd[(t + Radix - 1) % Radix]));
            }
            const Pair e = add(aa, mul(powers[k], bb));
            const Pair o = add(ab, ab);
            const Pair i_o{reduce(p - o.b), o.a};
            Pair* row = data + std::size_t(r) * length;
            row[k] = add(e, i_o);
            if (partner != k) row[partner] = conjugate(sub(e, i_o));
        }
    }
}

}  // namespace detail

// Pair j holds the weighted even and odd digits at row j % radix, column
// j % length. All components are canonical residues modulo detail::p.
inline void square(std::vector<Pair>& data, unsigned radix, unsigned length, Pair root) {
    if ((radix != 5 && radix != 11) || length < 2 || !std::has_single_bit(length) ||
        (detail::p + 1) % length || data.size() != std::size_t(radix) * length) {
        throw std::invalid_argument("invalid radix, row length or data size");
    }
    std::vector<Pair> powers(length / 2 + 1);
    powers[0] = {1, 0};
    for (unsigned k = 1; k < powers.size(); ++k) {
        powers[k] = detail::mul(powers[k - 1], root);
    }
    if (powers.back() != Pair{detail::p - 1, 0} ||
        detail::mul(root, detail::conjugate(root)) != Pair{1, 0}) {
        throw std::invalid_argument("expected a primitive norm-one root");
    }
    for (unsigned r = 0; r < radix; ++r) {
        detail::transform(data.data() + std::size_t(r) * length, length, powers, false);
    }
    if (radix == 5) detail::square_rows<5>(data.data(), length, powers);
    else detail::square_rows<11>(data.data(), length, powers);
    for (unsigned r = 0; r < radix; ++r) {
        detail::transform(data.data() + std::size_t(r) * length, length, powers, true);
    }
}

}  // namespace oracle
