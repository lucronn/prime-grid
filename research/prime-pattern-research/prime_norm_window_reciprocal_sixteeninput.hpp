#pragma once

#include "prime_norm_window_reciprocal_verify.hpp"
#include <array>
#include <cstddef>
#include <cstdint>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

namespace paired::input_detail {

using Integer = reciprocal::detail::ChainInteger;

// The reduced controls instantiate the identical code at smaller common widths.
template<unsigned R>
struct Fixture {
    static_assert(R % 40 == 4 && R % 36 == 0 && R >= 36*121);
    static constexpr unsigned m = R/40, n = R/36, groups = (m+255)/256;
    static constexpr std::int64_t B = std::int64_t{1} << 40;
    static constexpr std::int64_t H = std::int64_t{1} << 35;
    std::vector<std::int64_t> shortRow, longRow;
    std::array<std::uint64_t, 27> shortTaps{};
    std::array<std::uint64_t, 10> longTaps{};
    std::vector<std::uint32_t> table;

    explicit Fixture(unsigned seed) : shortRow(2*m+1), longRow(2*n), table(2*groups*34) {
        // Separate reproducible streams for timing fixtures, not a randomness proof.
        std::mt19937_64 digits(seed), taps((1ull << 32)+seed), levels((2ull << 32)+seed);
        makeTable(levels);
        // 2^359 <= u < 5*2^357. Then (u-3)/6 is an admissible progression origin.
        for (auto& limb : longTaps) limb = taps() & ((1ull << 36)-1);
        longTaps[9] = (1ull << 35) | (longTaps[9] & ((1ull << 33)-1));
        std::uint64_t rest = 0;
        for (unsigned j = 1; j < 10; ++j) rest += 4*longTaps[j];
        while ((rest+longTaps[0]) % 6 != 3) longTaps[0] = taps() & ((1ull << 36)-1);
        Integer u, modulus, x, top;
        multiplier(u.value);
        reciprocal::detail::chainModulus(modulus.value, u.value, R);
        mpz_export(shortTaps.data(), nullptr, -1, 8, 0, 24, u.value);
        mpz_mul(x.value, u.value, u.value);
        mpz_sub_ui(x.value, x.value, 1);
        mpz_export(shortTaps.data()+9, nullptr, -1, 8, 0, 24, x.value);

        // Y=L*x, X=(L/2^16)*x modulo N. Since N=1 mod 2^16,
        // X=(Y+k*N)/2^16 is integral. Keep the balanced top below +128.
        auto draw = [&]() { return std::int64_t(digits() & ((1ull << 36)-1))-H; };
        for (auto& digit : longRow) digit = draw();
        std::int64_t k;
        do {
            longRow[0] = draw();
            k = ((32768-longRow[0]) & 65535)-32768;
        } while (k >= 32640);
        reciprocal::detail::importChainRow(x.value, longRow.data(), longRow.size());
        if (k < 0) mpz_submul_ui(x.value, modulus.value, -k);
        else mpz_addmul_ui(x.value, modulus.value, k);
        if (!mpz_divisible_2exp_p(x.value, 16)) throw std::runtime_error("inexact fixture scale");
        mpz_tdiv_q_2exp(x.value, x.value, 16);
        mpz_fdiv_q_2exp(top.value, x.value, 80*m);
        mpz_fdiv_r_2exp(x.value, x.value, 80*m);
        mpz_export(shortRow.data(), nullptr, -1, 8, 0, 24, x.value);
        std::int64_t incoming = 0;
        for (unsigned i = 0; i < 2*m; ++i) {
            const auto shift = (shortRow[i]+threshold(i)) >> 40;
            shortRow[i] += incoming-B*shift;
            incoming = shift;
        }
        shortRow.back() = mpz_get_si(top.value)+incoming;
        checkShortRange(shortRow.data());
    }

    void check(const std::int64_t* output, bool shortWidth, unsigned factor, unsigned steps) const {
        if (!output || (factor != 1 && factor != 3 && factor != 6))
            throw std::runtime_error("invalid paired endpoint parameters");
        if (shortWidth) checkShortRange(output);
        else if (output[0] < -H || output[0] >= H) throw std::runtime_error("18M first digit out of range");

        // Compute in the common Y=L*x scale for both paths. Reimport each call
        // so a changed row or multiplier can never reuse a stale reference.
        Integer u, y, work;
        multiplier(u.value);
        reciprocal::detail::importChainRow(y.value, longRow.data(), longRow.size());
        for (unsigned step = 0; step < steps; ++step)
            reciprocal::detail::chainSquare(y.value, work.value, u.value, R, factor);

        if (shortWidth) {
            // The recoded 40-bit digits can be almost a full radix from
            // zero. Normalize them before import and retain the signed top.
            std::vector<std::uint64_t> digits(2*m);
            std::int64_t carry = 0;
            for (unsigned i = 0; i < 2*m; ++i) {
                const auto digit = output[i]+carry;
                digits[i] = digit & (B-1);
                carry = digit < 0 ? -1 : 0;
            }
            mpz_import(work.value, digits.size(), -1, 8, 0, 24, digits.data());
            mpz_mul_2exp(work.value, work.value, 16);
            mpz_sub(y.value, y.value, work.value);
            mpz_set_si(work.value, output[2*m]+carry);
            mpz_mul_2exp(work.value, work.value, 80*m+16);
        } else {
            reciprocal::detail::importChainRow(work.value, output, 2*n);
        }
        mpz_sub(y.value, y.value, work.value);
        if (!mpz_sgn(y.value)) return;
        // The comparison has at most a 16-bit quotient even after the
        // 16M top digit has been scaled up by 2^16.
        reciprocal::detail::chainModulus(work.value, u.value, R);
        if (!mpz_divisible_p(y.value, work.value))
            throw std::runtime_error(shortWidth ? "16M GMP endpoint mismatch" : "18M GMP endpoint mismatch");
    }

private:
    void multiplier(mpz_ptr u) const {
        for (auto limb : longTaps)
            if (limb >= (1ull << 36)) throw std::runtime_error("18M tap out of range");
        mpz_import(u, longTaps.size(), -1, 8, 0, 28, longTaps.data());
    }

    void makeTable(std::mt19937_64& rng) {
        std::uint32_t previous = 0;
        for (unsigned tile = 0; tile < 2*groups; ++tile) {
            auto* words = table.data()+34*tile;
            words[32] = std::uint32_t(rng() & 0xffffff);
            words[33] = previous;
            const unsigned start = (tile % groups)*256;
            for (unsigned j = 0; j < 256 && start+j < m; ++j) {
                const auto level = std::uint32_t(rng() & 15);
                words[j/8] |= level << (4*(j%8));
                previous = (level << 24) | words[32];
            }
        }
        table[33] = previous;  // The boundary kernel reads this, incoming at zero stays zero.
    }

    std::int64_t threshold(unsigned i) const {
        const unsigned j = i % m;
        const auto* words = table.data()+34*((i/m)*groups+j/256);
        const auto level = (words[(j%256)/8] >> (4*(j%8))) & 15;
        return (((128ll*level+63) << 24)+2*words[32]+1) << 5;
    }

    void checkShortRange(const std::int64_t* row) const {
        constexpr unsigned count = 2*m;
        for (unsigned i = 0; i < count; ++i) {
            const auto offset = threshold(i);
            const int previous = i ? 1 : 0;
            if (row[i] < -offset-previous || row[i] >= B-offset+previous)
                throw std::runtime_error("paired digit out of range at " + std::to_string(i));
        }
        // Removing the last shift must yield a signed eight-bit top. Allow
        // any legitimate previous shift, including an exact threshold tie.
        const auto last = row[count-1], offset = threshold(count-1);
        for (int previous = -1; previous <= 1; ++previous) {
            const auto local = last-previous;
            if (local < -offset || local >= B-offset) continue;
            const auto adjustment = (local+B/2) >> 40;
            if (row[count] >= -128-adjustment && row[count] <= 127-adjustment) return;
        }
        throw std::runtime_error("16M top digit out of range");
    }
};

} // namespace paired::input_detail

namespace paired {
struct Input : input_detail::Fixture<166096404> {
    explicit Input(unsigned seed) : Fixture(seed) {}
};
} // namespace paired
