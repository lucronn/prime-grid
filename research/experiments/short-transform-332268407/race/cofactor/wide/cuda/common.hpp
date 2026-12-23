#pragma once

#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

using U = uint32_t;
using W = uint64_t;
using Big = __uint128_t;
using Clock = std::chrono::steady_clock;

struct Block { W start, packed; };
struct Strike { U x, y, z, w; };
struct Sample { W k, low, high; };

constexpr U width = 8192, wheel = 4620;
constexpr U target = 1000000007;
constexpr W b1 = 11000000, b2 = 2800010640;

inline void require(bool ok, const std::string& why) {
    if (!ok) throw std::runtime_error(why);
}
