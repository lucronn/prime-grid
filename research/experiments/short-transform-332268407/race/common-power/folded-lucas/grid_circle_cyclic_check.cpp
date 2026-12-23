// Independent direct enumeration of the 31 cyclic grid buckets.
// Build with clang++ -O3 -std=c++17. Pass a and b as decimal 96-bit integers.
#include <array>
#include <cstdio>
#include <numeric>

using Wide = unsigned __int128;
constexpr unsigned exponent = 332'192'831;
constexpr unsigned modulus = 7 * 11 * 13;
constexpr unsigned bucket_size = 5U << 19;
constexpr Wide scale = Wide{1} << 96;
constexpr unsigned polynomial = (1U << 26) | (1U << 14) | (1U << 10) |
                                (1U << 8) | (1U << 7) | (1U << 6) |
                                (1U << 4) | (1U << 1) | 1U;

bool decimal96(const char* input, Wide& value) {
    value = 0;
    if (!*input) return false;
    for (; *input; ++input) {
        if (*input < '0' || *input > '9') return false;
        value = value * 10 + (*input - '0');
        if (value >= scale) return false;
    }
    return true;
}

unsigned power_of_two(unsigned n) {
    unsigned result = 1;
    unsigned base = 2;
    while (n) {
        if (n & 1U) result = result * base % modulus;
        base = base * base % modulus;
        n >>= 1;
    }
    return result;
}

int main(int argc, char** argv) {
    Wide a, b;
    if (argc != 3 || !decimal96(argv[1], a) || !decimal96(argv[2], b)) {
        std::fputs("Expected two unsigned 96-bit decimal arguments\n", stderr);
        return 1;
    }
    std::array<bool, modulus> coprime{};
    for (unsigned r = 0; r < modulus; ++r) {
        coprime[r] = std::gcd(r, modulus) == 1;
    }

    // Track n_i modulo 1001. When the 96-bit accumulator wraps,
    // the modular step is 120(B-M) instead of 120B, for M = 2^p-1.
    const unsigned m = (power_of_two(exponent) + modulus - 1) % modulus;
    const unsigned weight = 120 * power_of_two(exponent - 96) % modulus;
    const unsigned step = static_cast<unsigned>(b * weight % modulus);
    const unsigned wrap = 120 * m % modulus;
    const unsigned delta[] = {step, (step + modulus - wrap) % modulus};
    unsigned residue = static_cast<unsigned>((17 + 120 * m + a * weight) % modulus);
    Wide low = a;
    for (unsigned group = 1; group <= 31; ++group) {
        unsigned count = 0;
        unsigned checksum = 0;
        unsigned power = 1;
        for (unsigned j = 0; j < bucket_size; ++j) {
            if (coprime[residue]) {
                ++count;
                checksum ^= power;
            }
            power <<= 1;
            if (power & (1U << 26)) power ^= polynomial;

            low += b;
            residue += delta[low >= scale];
            if (residue >= modulus) residue -= modulus;
            low &= scale - 1;
        }
        std::printf("%u %u\n", count, checksum);
    }
}
