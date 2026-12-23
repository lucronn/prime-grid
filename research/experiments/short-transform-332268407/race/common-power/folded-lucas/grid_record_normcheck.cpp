// Verify the signed j, unsigned p records directly against 2^E - (1+j*2^R)^2.
#include <array>
#include <cstdint>
#include <ctime>
#include <fstream>
#include <iostream>
#include <vector>

namespace {
constexpr uint32_t E = 332192841;
constexpr uint32_t R = 166096393;
constexpr int64_t J = 189812531;
constexpr uint32_t lower = 16777215;
constexpr uint32_t upper = 536838145;

uint32_t read_le(const unsigned char *p) {
    return uint32_t(p[0]) | (uint32_t(p[1]) << 8) |
           (uint32_t(p[2]) << 16) | (uint32_t(p[3]) << 24);
}

std::vector<bool> sieve_odd_composites() {
    std::vector<bool> composite(upper / 2 + 1);
    for (uint32_t p = 3; p * p <= upper; p += 2) {
        if (composite[p / 2]) continue;
        for (uint32_t k = p * p / 2; k < composite.size(); k += p)
            composite[k] = true;
    }
    return composite;
}

// Both powers are evaluated independently by binary exponentiation mod p^2.
// During powering, residues are scaled by 2^64 (Montgomery representation).
struct ModSquare {
    const uint64_t m;
    uint64_t neg_inverse;
    const uint64_t one;

    explicit ModSquare(uint32_t p) : m(uint64_t(p) * p), one((-m) % m) {
        uint64_t inverse = 1;
        for (int i = 0; i < 6; ++i) inverse *= 2 - m * inverse;
        neg_inverse = -inverse;
    }

    uint64_t multiply(uint64_t a, uint64_t b) const {
        // m < 2^58, so the sum fits in 128 bits.
        const __uint128_t product = __uint128_t(a) * b;
        const uint64_t correction = uint64_t(product) * neg_inverse;
        const uint64_t result = (product + __uint128_t(correction) * m) >> 64;
        return result >= m ? result - m : result;
    }

    uint64_t power2(uint32_t exponent) const {
        uint64_t value = one;
        for (uint32_t bit = 1u << 28; bit; bit >>= 1) {
            value = multiply(value, value);
            if (exponent & bit) {
                value += value;
                if (value >= m) value -= m;
            }
        }
        return value;
    }

    uint64_t residue(int64_t j) const {
        // Multiplication by an unscaled scalar also removes the scaling.
        const uint64_t lhs = multiply(power2(E), 1);
        const uint64_t offset = multiply(power2(R), j < 0 ? -j : j);
        const uint64_t term = j < 0 ? m + 1 - offset : 1 + offset;
        const uint64_t rhs = (__uint128_t(term) * term) % m;
        return lhs >= rhs ? lhs - rhs : lhs + m - rhs;
    }
};
} // namespace

int main(int argc, char **argv) {
    const std::clock_t start = std::clock();
    if (argc != 2) {
        std::cerr << "Usage: grid_record_normcheck grid_record_normhits.u32le\n";
        return 2;
    }
    std::ifstream input(argv[1], std::ios::binary);
    if (!input) {
        std::cerr << "Cannot open " << argv[1] << '\n';
        return 2;
    }

    const auto composite = sieve_odd_composites();
    std::vector<bool> seen(J + 1);
    std::array<unsigned char, 8> row;
    uint64_t count = 0, repeated_factors = 0;
    while (input.read(reinterpret_cast<char *>(row.data()), row.size())) {
        ++count;
        const uint32_t raw = read_le(row.data());
        const int64_t j = raw < (1u << 31) ? raw : int64_t(raw) - (int64_t(1) << 32);
        const uint32_t p = read_le(row.data() + 4);
        auto fail = [&](const char *reason) {
            std::cerr << "Record " << count << " j=" << j << " p=" << p << " " << reason << '\n';
            return 1;
        };
        const int64_t r = (j % 12 + 12) % 12;
        if (j < -J || j > J || !(r == 3 || r == 5 || r == 9 || r == 11))
            return fail("invalid label");
        const size_t index = (j + J) / 2;
        if (seen[index]) return fail("duplicate label");
        seen[index] = true;
        if (p <= lower || p > upper || !(p & 1) || composite[p / 2])
            return fail("divisor outside range or composite");

        const uint64_t residue = ModSquare(p).residue(j);
        if (residue % p) return fail("does not divide N(j)");
        if (!residue) {
            ++repeated_factors;
            std::cout << "p^2 divides N(j): j=" << j << " p=" << p << '\n';
        }
    }
    if (!input.eof() || input.bad() || input.gcount() || !count) {
        std::cerr << "Empty, unreadable or truncated file after " << count << " records\n";
        return 1;
    }
    std::cout << "Verified distinct labels and prime divisors: " << count
              << "  p^2 hits: " << repeated_factors
              << "  CPU seconds: " << double(std::clock() - start) / CLOCKS_PER_SEC << '\n';
}
