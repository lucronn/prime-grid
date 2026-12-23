// Sieve n_j = (2^30 + 1 + 6j) 2^332192808 - 1 for 0 <= j < count.
// The inclusive trial bound is count. Output survivor bits, low index first.
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

constexpr uint32_t exponent = 332192808;
constexpr uint32_t base = (1U << 30) + 1;
constexpr uint32_t full_count = 1U << 27;

using Bits = std::vector<uint8_t>;

static bool test(const Bits& bits, uint32_t i) {
    return (bits[i / 8] >> (i % 8)) & 1;
}

// Compute 2^(-m) from the inverse of 2 by right-to-left powering.
static uint32_t inverse_power(uint32_t prime) {
    uint64_t x = (prime + 1) / 2;
    uint64_t y = 1;
    for (uint32_t n = exponent; n; n >>= 1) {
        if (n & 1) y = y * x % prime;
        x = x * x % prime;
    }
    return y;
}

// Independently compute 2^m from 2 by left-to-right powering.
static uint64_t forward_power(uint32_t prime) {
    uint64_t x = 1;
    for (uint32_t bit = 1U << 28; bit; bit >>= 1) {
        x = x * x % prime;
        if (exponent & bit) {
            x *= 2;
            if (x >= prime) x -= prime;
        }
    }
    return x;
}

int main(int argc, char** argv) try {
    if (argc != 2) throw std::invalid_argument("expected position count");
    const auto size = std::stoul(argv[1]);
    if (size < 16 || size > full_count || size % 16)
        throw std::invalid_argument("use a multiple of 16 through 2^27");
    const uint32_t count = size;

    // Sieve odd integers at half their numerical index.
    Bits composite(count / 16);
    for (uint32_t p = 3; p*p <= count; p += 2) {
        if (test(composite, p/2)) continue;
        for (uint32_t i = p*p/2; i < count/2; i += p)
            composite[i / 8] |= 1U << (i % 8);
    }

    // 2 and 3 never divide the inputs. Each larger prime gives exactly
    // one forbidden residue because 6 * 2^m is invertible modulo p.
    Bits survivors(count / 8, 0xff);
    uint32_t primes = 2;
    uint64_t prime_sum = 5;
    uint64_t checks = 0;
    for (uint32_t p = 5; p <= count; p += 2) {
        if (test(composite, p/2)) continue;
        ++primes;
        prime_sum += p;
        uint32_t residue = (inverse_power(p) + p - base % p) % p;
        while (residue % 6) residue += p;
        const uint32_t start = residue / 6;
        if (start >= p) throw std::runtime_error("noncanonical residue");

        const uint64_t coefficient = forward_power(p);
        // k_j < 2^31 and p < 2^27, so the check fits in 58 bits.
        for (uint32_t j = start; j < count; j += p) {
            if (coefficient * (base + 6*j) % p != 1)
                throw std::runtime_error("incorrect factor");
            survivors[j / 8] &= ~(1U << (j % 8));
            ++checks;
        }
    }
    uint32_t kept = 0;
    uint64_t sum = 0;
    for (uint32_t j = 0; j < count; ++j) {
        if (test(survivors, j)) {
            ++kept;
            sum += base + 6*j;
        }
    }
    std::cout.write(reinterpret_cast<const char*>(survivors.data()), survivors.size());
    if (!std::cout) throw std::runtime_error("bitmap output failed");
    std::cerr << primes << " " << prime_sum << " " << checks << " "
              << kept << " " << sum << "\n";
    return 0;
} catch (const std::exception& err) {
    std::cerr << err.what() << "\n";
    return 1;
}
