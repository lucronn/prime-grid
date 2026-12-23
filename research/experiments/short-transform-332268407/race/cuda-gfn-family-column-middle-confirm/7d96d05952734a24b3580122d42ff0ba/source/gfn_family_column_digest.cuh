// Record the checked d=484 compact residue, normalized independently of redraws.
#pragma once
#include <cuda_runtime.h>
#include <cstdint>

#if defined(__CUDA_ARCH__)
namespace column_cache {
void record(int, const unsigned*, const std::uint8_t*);
}
#else
#include "gfn_discovery_match_warm.h"
#include <cstdio>

namespace column_cache {
inline void record(int step, const unsigned* device_words, const std::uint8_t* device_bits) {
    using parity_restart::detail::require;
    constexpr auto n = parity_restart::detail::length;
    constexpr auto word_bytes = 11*n*sizeof(unsigned);
    static_assert(n == (1u << 21) && sizeof(unsigned) == 4 && match_warm::detail::width == 20);
    require(step == 28 || step == 1612 || step == 3196 || step == 4780 || step == 6364,
            "canonical step");
    require(device_words && device_bits, "canonical device pointers");
    const auto a = reinterpret_cast<std::uintptr_t>(device_words);
    const auto b = reinterpret_cast<std::uintptr_t>(device_bits);
    require(a < b ? b-a >= word_bytes : a-b >= n, "canonical device overlap");

    parity_restart::detail::Image words(11*n);
    parity_restart::detail::Bits bits(n);
    require(cudaMemcpy(words.data(), device_words, word_bytes, cudaMemcpyDeviceToHost) == cudaSuccess,
            "canonical words copy");
    require(cudaMemcpy(bits.data(), device_bits, n, cudaMemcpyDeviceToHost) == cudaSuccess,
            "canonical parity copy");
    const auto bytes = match_warm::detail::canonical(words.data(), bits.data(), n);
    const auto half = bytes.size()/2;
    const auto low = match_warm::detail::digest(bytes.data(), half);
    const auto high = match_warm::detail::digest(bytes.data()+half, half);
    if (step == 28) {
        // Independent GMP expansion of 3^0x15e064a8 / 484, gfn_discovery_plane_witness.py.
        require(low == "82ee0295cdffa7fe594af4b84f2568a8e0866b1f317cd454f239d9c049b3adcb" &&
                high == "97bbb48fe00797e31d2410d99eba41d22222766a746f02330086053d6624b480",
                "canonical warm digests");
    }
    require(std::printf("CANONICAL %d %s %s\n", step, low.c_str(), high.c_str()) > 0,
            "canonical output");
}
} // namespace column_cache
#endif
