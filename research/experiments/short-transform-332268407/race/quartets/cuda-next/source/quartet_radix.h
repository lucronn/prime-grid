#pragma once

#include <stdint.h>

// Compile with -DQUARTET_ODD=... in both the CUDA and host translation units.
#ifndef QUARTET_ODD
#define QUARTET_ODD 79200457
#endif

namespace quartet_radix {
constexpr uint32_t D = QUARTET_ODD;
static_assert(D % 2 && D >= 75000000 && D <= 91000000, "unsupported odd part");

// B=D*2^53. The bias is (B+B^2)/2 + 2^24*B^2. Since D^2=1 mod 8,
// its words starting at 106 and 133 bits use only 64-bit operations.
constexpr int64_t square = int64_t(D)*D;
constexpr int64_t partial = (square >> 1) + (int64_t(1) << 24);
constexpr int64_t bias106 = partial & ((1 << 27)-1);
constexpr int64_t bias133 = (square >> 3) + (partial >> 27);
}
