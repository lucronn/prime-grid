// Enumerate all eligible prime Q and all actual divisors, without censoring.
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <numeric>
#include <vector>

#ifdef NDEBUG
#error Enable the independent prime and order checks.
#endif

namespace {
using Wide = unsigned __int128;
using Mask = std::array<uint32_t, 3>;
static_assert(std::endian::native == std::endian::little && sizeof(Mask) == 12);

struct Filter {
    uint32_t modulus;
    std::vector<Mask> rows;

    explicit Filter(uint32_t m) : modulus(m), rows(m) {
        for (uint32_t r = 0; r < m; ++r) {
            for (uint32_t j = 0; j < 96; ++j) {
                if (std::gcd(2 * (33 + j) * r + 1, m) == 1)
                    rows[r][j/32] |= uint32_t{1} << (j%32);
            }
        }
    }
};

class Powers {
    uint64_t q, negative_inverse;

    uint64_t product(uint64_t a, uint64_t b) const {
        // In Montgomery units. q < 2^37 keeps the addition inside 128 bits.
        const Wide wide = Wide(a) * b;
        const auto correction = uint64_t(wide) * negative_inverse;
        const auto value = uint64_t((wide + Wide(correction) * q) >> 64);
        return value >= q ? value - q : value;
    }

public:
    const uint64_t one;

    explicit Powers(uint64_t modulus) : q(modulus), one((-q) % q) {
        uint64_t inv = q;
        for (unsigned bits = 3; bits < 64; bits *= 2) inv *= 2 - q * inv;
        assert(q * inv == 1);
        negative_inverse = -inv;
    }

    uint64_t two_to(uint32_t p) const {
        uint64_t value = one;
        for (uint32_t bit = std::bit_floor(p); bit; bit >>= 1) {
            value = product(value, value);
            if (p & bit) {
                value *= 2;
                if (value >= q) value -= q;
            }
        }
        return value;
    }

    bool power_is_one(uint64_t base, uint32_t exponent) const {
        uint64_t value = base;
        for (uint32_t bit = std::bit_floor(exponent) >> 1; bit; bit >>= 1) {
            value = product(value, value);
            if (exponent & bit) value = product(value, base);
        }
        return value == one;
    }
};

bool trial_prime(uint64_t q) {
    for (uint64_t d = 3; d*d <= q; d += 2)
        if (q % d == 0) return false;
    return true;
}

struct Results {
    Mask eligible{}, hits{};
};

struct Totals {
    uint64_t rows = 0, powered = 0, fallbacks = 0, primes = 0, hits = 0, first = 0;
};

Results classify(uint32_t p, const std::vector<Filter>& filters, uint8_t archived, Totals& totals) {
    // kp = 0 or 3 mod 4 leaves Q = 1 or 7 mod 8.
    Mask keep;
    keep.fill(p % 4 == 1 ? 0xccccccccU : 0x99999999U);
    for (const auto& filter : filters) {
        const Mask& allowed = filter.rows[p % filter.modulus];
        for (int i = 0; i < 3; ++i) keep[i] &= allowed[i];
    }
    Results result;
    uint32_t first = 0;
    for (uint32_t i = 0; i < 3; ++i) {
        for (uint32_t word = keep[i]; word; word &= word - 1) {
            const uint32_t k = 33 + 32*i + std::countr_zero(word);
            const uint64_t q = 2 * uint64_t(k) * p + 1;
            assert(q % 8 == 1 || q % 8 == 7);
            const Powers arithmetic(q);
            const uint64_t y = arithmetic.two_to(p);
            ++totals.powered;
            if (!arithmetic.power_is_one(y, k)) continue;

            // If Q were composite, p could not divide phi(Q). Thus 2^(kp)=1
            // certifies prime Q except when 2^k=1. Test that exception directly.
            const Wide low = k == 128 ? ~Wide(0) : (Wide(1) << k) - 1;
            if (low % q == 0) {
                ++totals.fallbacks;
                if (!trial_prime(q)) continue;
            }
            ++totals.primes;
            result.eligible[i] |= word & -word;
            if (y == arithmetic.one) {
                ++totals.hits;
                result.hits[i] |= word & -word;
                if (!first) first = k;
            }
        }
    }
    assert(first == archived);
    totals.first += first != 0;
    ++totals.rows;
    return result;
}
} // namespace

int main(int argc, char** argv) {
    if (argc != 4) return 2;
    const std::filesystem::path source(argv[1]);
    std::ifstream records(source/"records.bin", std::ios::binary);
    std::ifstream extension(source/"more.bin", std::ios::binary);
    assert(records && extension);
    if (std::filesystem::exists(argv[2]) || std::filesystem::exists(argv[3])) return 2;
    std::ofstream opportunities(argv[2], std::ios::binary), hits(argv[3], std::ios::binary);
    assert(opportunities && hits);
    std::vector<Filter> filters;
    for (uint32_t m : {3*5*7, 11*13, 17*19, 23*29, 31*37, 41*43, 47*53, 59*61,
                       67*71, 73*79, 83*89, 97*101}) filters.emplace_back(m);
    Totals totals;
    uint32_t p;
    char fields[3];
    while (records.read(reinterpret_cast<char*>(&p), sizeof p)) {
        records.read(fields, sizeof fields);
        assert(records);
        if (p < 333'000'000) continue;
        assert(p < 450'000'000 && (p & 1));
        const int hit = extension.get();
        assert(hit >= 0 && hit <= 128 && (hit <= 32 ? hit : 0) == fields[2]);
        if (fields[2] != 0) continue;
        const auto row = classify(p, filters, uint8_t(hit), totals);
        opportunities.write(reinterpret_cast<const char*>(row.eligible.data()), sizeof(Mask));
        hits.write(reinterpret_cast<const char*>(row.hits.data()), sizeof(Mask));
    }
    opportunities.close();
    hits.close();
    assert(records.eof() && records.gcount() == 0 && extension.get() == EOF && extension.eof());
    assert(opportunities && hits && totals.rows == 5'107'068 && totals.first == 277'374);
    std::cout << "Exponents, powered, fallback, eligible, all hits, first hits "
              << totals.rows << " " << totals.powered << " " << totals.fallbacks << " "
              << totals.primes << " " << totals.hits << " " << totals.first << "\n";
}
