// Validate a compact d=484 endpoint by a six-plane CRT lift and signed carries.
#pragma once
#include <cuda_runtime.h>
#include <cstdint>

#if defined(__CUDA_ARCH__)
namespace column_lift {
void record(int, const unsigned*, const std::uint8_t*);
}
#else
#include "gfn_discovery_ordinary_compare.h"
#include "gfn_discovery_match_warm.h"
#include <algorithm>
#include <cstddef>
#include <cstdio>
#include <vector>
#include <gmpxx.h>

namespace column_lift {
namespace detail {
using ordinary_compare::detail::require;
using ordinary_compare::detail::disjoint;
constexpr std::size_t width = 20;

// With |digit| <= C, an incoming carry in [-2,1] takes at most two
// corrections. A negative terminal carry may also add two at the head.
inline int store(mpz_class& digit, int incoming, const mpz_class& base, std::uint8_t* dest) {
    digit += incoming;
    int carry = 0;
    while (digit < 0) {
        digit += base;
        --carry;
    }
    if (digit >= base) {
        digit -= base;
        ++carry;
    }
    std::fill_n(dest, width, 0);
    mpz_export(dest, nullptr, -1, 1, 0, 0, digit.get_mpz_t());
    return carry;
}

inline std::vector<std::uint8_t> canonical(const unsigned* words, const std::uint8_t* bits,
                                           std::size_t n) {
    namespace plan = ordinary_constants;
    require(words && bits && n && n <= plan::length && n%2 == 0, "lift shape");
    require(disjoint(words, 11*n*sizeof(unsigned), bits, n), "lift input overlap");
    const mpz_class base(plan::radix);
    require(base > 2 && mpz_sizeinbase(base.get_mpz_t(), 2) <= 8*width, "lift radix");
    const ordinary_compare::detail::Lift lift(plan::fields, plan::scales, base);
    std::vector<std::uint8_t> bytes(n*width);
    mpz_class digit;
    int carry = 0;
    for (std::size_t i = 0; i < n; ++i) {
        // Lift::read uses six residues to reconstruct and validates all eleven.
        lift.read(digit, words+i, n);
        require(bits[i] == mpz_odd_p(digit.get_mpz_t()), "lift parity");
        carry = store(digit, carry, base, bytes.data()+i*width);
    }
    // C^n = -1. A second wrap covers -C^n-1. The residue -1 has no
    // unsigned n-digit encoding, so reject it instead of aliasing zero.
    for (int pass = 0; carry && pass < 2; ++pass) {
        carry = -carry;
        for (std::size_t i = 0; carry && i < n; ++i) {
            auto* dest = bytes.data()+i*width;
            mpz_import(digit.get_mpz_t(), width, -1, 1, 0, 0, dest);
            carry = store(digit, carry, base, dest);
        }
    }
    require(!carry, "lift exceptional residue");
    return bytes;
}
} // namespace detail

inline void record(int step, const unsigned* device_words, const std::uint8_t* device_bits) {
    using detail::require;
    constexpr std::size_t n = ordinary_constants::length;
    constexpr std::size_t word_bytes = 11*n*sizeof(unsigned);
    static_assert(n == (1u << 21) && ordinary_constants::multiplier == 484);
    require(step == 28 || step == 1612 || step == 3196 || step == 4780 || step == 6364,
            "lift step");
    require(device_words && device_bits && detail::disjoint(device_words, word_bytes, device_bits, n),
            "lift device inputs");
    std::vector<unsigned> words(11*n);
    std::vector<std::uint8_t> bits(n);
    require(cudaMemcpy(words.data(), device_words, word_bytes, cudaMemcpyDeviceToHost) == cudaSuccess,
            "lift word copy");
    require(cudaMemcpy(bits.data(), device_bits, n, cudaMemcpyDeviceToHost) == cudaSuccess,
            "lift parity copy");
    const auto bytes = detail::canonical(words.data(), bits.data(), n);
    const auto half = bytes.size()/2;
    const auto low = match_warm::detail::digest(bytes.data(), half);
    const auto high = match_warm::detail::digest(bytes.data()+half, half);
    require(std::printf("CANONICAL %d %s %s\n", step, low.c_str(), high.c_str()) > 0,
            "lift output");
}
} // namespace column_lift
#endif
