// Read the original coverage stream and the corresponding (overlap, density)
// byte pairs. The Python reader pins the source digest, including the k field.
#include <array>
#include <bit>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <vector>

namespace {
constexpr int step = 30'030;
constexpr int reference = 15'113'803;
constexpr int radius = 6;
constexpr int middle_bit = 1 << 3;
struct Interval {
    int low, high;
};
constexpr Interval intervals[] = {{500'000, 84'000'000}, {333'000'000, 450'000'000}};
constexpr int limit = intervals[1].high + 12 * step;

// Each byte covers eight odd numbers. Every queried row has an odd
// center and starts above 2, so all six intervening even cells are blank.
class Sieve {
    std::vector<std::uint8_t> bits;

public:
    Sieve() : bits(limit / 16 + 2, 0xff) {
        bits[0] &= ~1;
        for (int p = 3; p * p <= limit; p += 2) {
            if (!prime(p)) continue;
            for (int n = p * p; n <= limit; n += 2 * p) {
                bits[n / 16] &= ~(1 << ((n / 2) % 8));
            }
        }
    }

    bool prime(int odd) const {
        return (bits[odd / 16] >> ((odd / 2) % 8)) & 1;
    }

    unsigned row(int center) const {
        const int first = (center - radius) / 2;
        const int index = first / 8;
        const unsigned pair = bits[index] | (bits[index + 1] << 8);
        return (pair >> (first % 8)) & 0x7f;
    }
};

using Mask = std::array<unsigned, 13>;

Mask reference_mask() {
    Mask mask{};
    for (int r = -radius; r <= radius; ++r) {
        for (int x = -radius; x <= radius; x += 2) {
            if (r == 0 && x == 0) continue;
            const int n = reference + r * step + x;
            int d = 3;
            while (d * d <= n && n % d != 0) d += 2;
            if (d * d > n) mask[r + radius] |= 1u << ((x + radius) / 2);
        }
    }
    return mask;
}

bool check_interval(Interval interval, const Sieve& sieve, const Mask& mask,
                    std::ifstream& coverage, std::ifstream& pixels) {
    std::uint64_t count = 0, overlaps = 0, densities = 0;
    for (int p = interval.low | 1; p < interval.high; p += 2) {
        if (!sieve.prime(p)) continue;
        unsigned char record[7], scores[2];
        if (!coverage.read(reinterpret_cast<char*>(record), sizeof record) ||
            !pixels.read(reinterpret_cast<char*>(scores), sizeof scores)) {
            std::cerr << "Incomplete input at p = " << p << '\n';
            return false;
        }
        const std::uint32_t stored = record[0] | (record[1] << 8) | (record[2] << 16)
                                   | (std::uint32_t{record[3]} << 24);
        if (stored != std::uint32_t(p) || record[6] > 32) {
            std::cerr << "Invalid coverage record at p = " << p << '\n';
            return false;
        }
        int overlap = 0, density = 0, single_count = 0, double_count = 0;
        for (int r = -radius; r <= radius; ++r) {
            unsigned row = sieve.row(p + r * step);
            if (r == 0) row &= ~middle_bit;
            overlap += std::popcount(row & mask[r + radius]);
            density += std::popcount(row);
            single_count += (row & middle_bit) != 0;
            if (r != 0) double_count += sieve.prime(p + 2 * r * step);
        }
        if (single_count != record[4] || double_count != record[5] ||
            overlap != scores[0] || density != scores[1]) {
            std::cerr << "Mismatch at p = " << p << ". Expected D, 2D, overlap, density: "
                      << single_count << ' ' << double_count << ' ' << overlap << ' '
                      << density << '\n';
            return false;
        }
        ++count;
        overlaps += overlap;
        densities += density;
    }
    std::cout << interval.low << " to " << interval.high << " exclusive: " << count
              << " exponents, overlap sum " << overlaps << ", density sum " << densities << '\n';
    return true;
}
}  // namespace

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "Usage: " << argv[0] << " records.bin pixels.bin\n";
        return 2;
    }
    std::ifstream coverage(argv[1], std::ios::binary), pixels(argv[2], std::ios::binary);
    if (!coverage || !pixels) {
        std::cerr << "Cannot open input files\n";
        return 1;
    }
    const auto mask = reference_mask();
    int marks = 0;
    for (unsigned row : mask) marks += std::popcount(row);
    if (marks != 34) {
        std::cerr << "Unexpected reference mask\n";
        return 1;
    }
    const Sieve sieve;
    for (const auto& interval : intervals) {
        if (!check_interval(interval, sieve, mask, coverage, pixels)) return 1;
    }
    if (coverage.peek() != EOF || pixels.peek() != EOF || coverage.bad() || pixels.bad()) {
        std::cerr << "Trailing input or read error\n";
        return 1;
    }
}
