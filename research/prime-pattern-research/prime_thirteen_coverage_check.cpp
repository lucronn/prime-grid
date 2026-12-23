// Independent stream for the 13-row Mersenne coverage comparison.
// Each record is x (four little-endian bytes), score at D, score at 2D,
// and the first k in [1,32] with 2^x = 1 mod (2kx+1), or zero.
// --extend emits only the first k in [1,128] for each prize-range prime.
#include <array>
#include <bit>
#include <cstdint>
#include <cstdio>
#include <numeric>
#include <string_view>
#include <vector>

namespace {
constexpr uint32_t step = 30'030;
struct Interval {
    uint32_t low, high;
};
constexpr Interval ranges[] = {{500'000, 84'000'000}, {333'000'000, 450'000'000}};
constexpr uint32_t limit = ranges[1].high + 12 * step;

// One unsegmented sieve. Every query is odd, at least 3 and at most limit.
class OddPrimes {
    std::vector<uint64_t> composite;

public:
    OddPrimes() : composite(limit / 128 + 1) {
        for (uint32_t p = 3; p * p <= limit; p += 2) {
            if (!prime(p)) continue;
            for (uint32_t x = p * p; x <= limit; x += 2 * p) {
                composite[x / 128] |= uint64_t{1} << ((x / 2) % 64);
            }
        }
    }

    bool prime(uint32_t x) const {
        return ((composite[x / 128] >> ((x / 2) % 64)) & 1) == 0;
    }

    uint8_t neighbors(uint32_t x, uint32_t spacing) const {
        uint8_t count = 0;
        for (uint32_t j = 1; j <= 6; ++j) {
            count += prime(x - j * spacing);
            count += prime(x + j * spacing);
        }
        return count;
    }
};

// For every small modulus, bit k-1 survives in the row for x mod m
// exactly when gcd(2kx+1,m)=1. Group small primes to shorten lookups.
using Wheel = std::vector<std::vector<uint32_t>>;
Wheel make_wheel(uint32_t offset) {
    Wheel wheel;
    for (uint32_t m : {3*5*7, 11*13, 17*19, 23*29, 31*37,
                       41*43, 47*53, 59*61, 67*71, 73*79}) {
        auto& rows = wheel.emplace_back(m, 0);
        for (uint32_t r = 0; r < m; ++r) {
            for (uint32_t k = 1; k <= 32; ++k) {
                if (std::gcd(2 * (offset + k) * r + 1, m) == 1) {
                    rows[r] |= uint32_t{1} << (k - 1);
                }
            }
        }
    }
    return wheel;
}

bool divides(uint32_t x, uint64_t q) {
    // Montgomery radix R=2^64. q^2 is 1 modulo 8, so q starts with
    // three correct inverse bits. Newton doubles that precision each round.
    uint64_t inverse = q;
    for (unsigned bits = 3; bits < 64; bits *= 2) {
        inverse *= 2 - q * inverse;
    }
    const uint64_t negative_inverse = -inverse;
    const uint64_t one = (-q) % q;  // unsigned wrap gives (R-q) mod q
    uint64_t value = 2 * one;
    if (value >= q) value -= q;

    // The leading exponent bit has already supplied a factor of two.
    // q < 2^37, so the corrected square fits in 128 bits and the
    // quotient by R is below 2q. Multiplication by two is just doubling.
    using Wide = unsigned __int128;
    for (uint32_t bit = std::bit_floor(x) >> 1; bit; bit >>= 1) {
        const Wide square = Wide(value) * value;
        const uint64_t correction = uint64_t(square) * negative_inverse;
        value = uint64_t((square + Wide(correction) * q) >> 64);
        if (value >= q) value -= q;
        if (x & bit) {
            value *= 2;
            if (value >= q) value -= q;
        }
    }
    return value == one;
}

uint8_t first_hit(uint32_t x, const Wheel& wheel, uint32_t offset) {
    // Each prime divisor has order x for the base 2, so is >= 2x+1.
    // Here q <= 256x+1 < (2x+1)^2, so a divisor q must itself be prime.
    // Since x is odd, 2 is then a square mod q and q = 1 or 7 mod 8.
    // This permits k = 0 or -x mod 4. All wheel primes are below q.
    uint32_t mask = x % 4 == 1 ? 0xccccccccU : 0x99999999U;
    for (const auto& rows : wheel) {
        mask &= rows[x % uint32_t(rows.size())];
    }
    while (mask) {
        const uint32_t k = offset + 1 + std::countr_zero(mask);
        if (divides(x, uint64_t{2} * k * x + 1)) return uint8_t(k);
        mask &= mask - 1;
    }
    return 0;
}
}  // namespace

int main(int argc, char** argv) {
    const bool extend = argc == 2 && std::string_view(argv[1]) == "--extend";
    if (argc != 1 && !extend) return 2;
    const OddPrimes primes;
    std::vector<Wheel> wheels;
    for (uint32_t offset = 0; offset < (extend ? 128U : 32U); offset += 32) {
        wheels.push_back(make_wheel(offset));
    }
    std::array<uint8_t, 7 * 8192> buffer;
    std::size_t used = 0;
    for (const auto& [low, high] : ranges) {
        if (extend && low < ranges[1].low) continue;
        for (uint32_t x = low | 1U; x < high; x += 2) {
            if (!primes.prime(x)) continue;
            if (!extend) {
                for (unsigned shift = 0; shift < 32; shift += 8) {
                    buffer[used++] = uint8_t(x >> shift);
                }
                buffer[used++] = primes.neighbors(x, step);
                buffer[used++] = primes.neighbors(x, 2 * step);
            }
            uint8_t k = 0;
            for (uint32_t j = 0; j < wheels.size() && !k; ++j) {
                k = first_hit(x, wheels[j], 32 * j);
            }
            buffer[used++] = k;
            if (used == buffer.size()) {
                if (std::fwrite(buffer.data(), 1, used, stdout) != used) return 1;
                used = 0;
            }
        }
    }
    if (std::fwrite(buffer.data(), 1, used, stdout) != used) return 1;
    return std::fflush(stdout) == 0 ? 0 : 1;
}
