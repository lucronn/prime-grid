#pragma once

#include "prime_norm_window_reciprocal_verify.hpp"
#include <array>
#include <bit>
#include <cstdint>
#include <cstring>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

namespace paired::unit_detail {

// Input and output are logical rows in the L*x scale, L=2^(40*m).
// The CPU controls instantiate the same fixture at reduced half lengths.
template<unsigned m>
struct Fixture {
    static_assert(m >= 23);
    static constexpr unsigned groups = (m+255)/256;
    static constexpr std::int64_t B = 1ll << 40;
    static constexpr std::int64_t H = B/2;
    std::vector<std::int64_t> row;
    std::array<std::uint64_t, 9> taps{};
    std::vector<std::uint32_t> table;

    explicit Fixture(unsigned seed) : row(2*m), table(2*groups*34) {
        // Separate reproducible timing streams. The high three bits of u
        // give 2^359 <= u < 5*2^357, an admissible ten-limb origin.
        std::mt19937_64 digits(seed), multiplier((1ull << 32)+seed), levels((2ull << 32)+seed);
        for (auto& limb : taps) limb = multiplier() & (B-1);
        taps.back() = H | (taps.back() & ((1ull << 37)-1));
        std::uint64_t rest = 0;
        for (unsigned j = 1; j < taps.size(); ++j) rest += 4*taps[j];
        while ((rest+taps[0]) % 6 != 3) taps[0] = multiplier() & (B-1);

        std::uint32_t previous = 0;
        for (unsigned tile = 0; tile < 2*groups; ++tile) {
            auto* words = table.data()+34*tile;
            words[32] = std::uint32_t(levels() & 0xffffff);
            words[33] = previous;
            const unsigned start = (tile % groups)*256;
            for (unsigned j = 0; j < 256 && start+j < m; ++j) {
                const auto t = std::uint32_t(levels() & 15);
                words[j/8] |= t << (4*(j%8));
                previous = (t << 24) | words[32];
            }
        }
        // Metadata records the sampled last level, even though emission
        // overrides that one threshold. The incoming shift at zero is zero.
        table[33] = previous;
        std::int64_t incoming = 0;
        for (unsigned i = 0; i < 2*m; ++i) {
            const auto d = std::int64_t(digits() & (B-1))-H;
            const auto shift = (d+threshold(i)) >> 40;
            row[i] = d-B*shift+incoming;
            incoming = shift;
        }
        if (incoming) throw std::runtime_error("unit fixture emitted a top digit");
    }

    void check(const std::int64_t* output, unsigned factor, unsigned steps) const {
        if (!output || row.size() != 2*m || table.size() != 2*groups*34 ||
            (factor != 1 && factor != 3 && factor != 6))
            throw std::runtime_error("invalid unit endpoint parameters");
        for (auto limb : taps)
            if (limb >= B) throw std::runtime_error("unit tap exceeds 40 bits");

        reciprocal::detail::ChainInteger u, expected, work;
        mpz_import(u.value, taps.size(), -1, 8, 0, 24, taps.data());
        importRow(expected.value, row.data());
        for (unsigned j = 0; j < steps; ++j)
            reciprocal::detail::chainSquare(expected.value, work.value, u.value, 40*m, factor);
        importRow(work.value, output);
        mpz_sub(expected.value, expected.value, work.value);
        if (!mpz_sgn(expected.value)) return;
        // The forced last digit bounds each representative by .501 L².
        reciprocal::detail::chainModulus(work.value, u.value, 40*m);
        if (mpz_cmpabs(expected.value, work.value))
            throw std::runtime_error("unit GMP endpoint mismatch");
    }

private:
    std::int64_t threshold(unsigned i) const {
        if (i == 2*m-1) return H;
        const unsigned j = i % m;
        const auto* words = table.data()+34*((i/m)*groups+j/256);
        const auto level = (words[(j%256)/8] >> (4*(j%8))) & 15;
        return (((128ll*level+63) << 24)+2ll*words[32]+1) << 5;
    }

    // Write five bytes per normalized digit directly to GMP. A borrow at
    // the high end represents subtraction of 2^(80*m), including partial limbs.
    void importRow(mpz_ptr out, const std::int64_t* source) const {
        static_assert(GMP_NUMB_BITS == 64 && std::endian::native == std::endian::little);
        constexpr mp_size_t size = (80*m+63)/64;
        auto* limbs = mpz_limbs_write(out, size);
        limbs[size-1] = 0;
        auto* bytes = reinterpret_cast<unsigned char*>(limbs);
        std::int64_t carry = 0;
        for (unsigned i = 0; i < 2*m; ++i) {
            const auto offset = threshold(i);
            const int prev = i ? 1 : 0;
            if (source[i] < -offset-prev || source[i] >= B-offset+prev) {
                mpz_limbs_finish(out, 0);
                throw std::runtime_error("unit digit out of range at " + std::to_string(i));
            }
            const auto digit = source[i]+carry;
            std::memcpy(bytes+5*i, &digit, 5);
            carry = digit < 0 ? -1 : 0;
        }
        if (carry) {
            mpn_neg(limbs, limbs, size);
            if constexpr (80*m % 64) limbs[size-1] &= (mp_limb_t{1} << (80*m % 64))-1;
        }
        mpz_limbs_finish(out, carry ? -size : size);
    }
};

} // namespace paired::unit_detail

namespace paired {
struct UnitInput : unit_detail::Fixture<1014*4096> {
    explicit UnitInput(unsigned seed) : Fixture(seed) {}
};
} // namespace paired
