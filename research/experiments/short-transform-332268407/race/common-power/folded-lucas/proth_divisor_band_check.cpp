// Independent trial sieve for 1 + 2^332192816 h_j. Write raw survivor bits,
// low label first. stderr counts trial primes >= 13 and all (prime, label) hits.
#include <array>
#include <charconv>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string_view>
#include <vector>

using Wide = __uint128_t;
using Factors = std::array<Wide, 26>;
constexpr uint32_t exponent = 332192816;
constexpr uint32_t max_limit = 1U << 22;
constexpr std::array<unsigned, 12> row_bits = {
    0, 2, 4, 6, 8, 10, 12, 14, 16, 18, 20, 22
};
constexpr std::array<unsigned, 14> column_bits = {
    1, 3, 5, 7, 9, 11, 13, 15, 17, 19, 21, 23, 24, 25
};
constexpr size_t rows = 1U << row_bits.size();
constexpr size_t columns = 1U << column_bits.size();

static Factors family() {
    // offset[i] = floor(p_i/q^3) - floor(2^124/q^3), using the least
    // prime in the prescribed class. Expand (1+q)^(2^i) through q^2.
    constexpr uint32_t offset[] = {
        19138, 52522, 4099, 44779, 27133, 16237, 38899, 49519, 77473,
        81697, 75139, 43579, 93793, 757, 22579, 3832, 14758, 3910,
        22354, 41932, 298, 5050, 40924, 17182, 75148, 76959
    };
    constexpr Wide q = 134217773;
    constexpr Wide step = q*q*q;
    constexpr Wide start = (Wide{1} << 124) / step;
    Factors factors;
    for (unsigned i = 0; i < factors.size(); ++i) {
        const Wide j = Wide{1} << i;
        const Wide tag = (1 + q*j + q*q*(j*(j-1)/2)) % step;
        factors[i] = (start + offset[i])*step + tag;
        if (factors[i] % 2310 != 1)
            throw std::runtime_error("invalid multiplier");
    }
    return factors;
}

template<size_t width>
static auto label_parts(const std::array<unsigned, width>& bits) {
    std::array<uint32_t, 1U << width> labels{};
    size_t count = 1;
    for (unsigned bit : bits) {
        for (size_t i = 0; i < count; ++i)
            labels[count+i] = labels[i] | (1U << bit);
        count *= 2;
    }
    return labels;
}

static uint32_t scale(uint32_t prime) {
    uint64_t result = 1;
    for (uint32_t bit = 1U << 28; bit; bit >>= 1) {
        result = result*result;
        if (exponent & bit) result *= 2;
        result %= prime;
    }
    return result;
}

// Only the multipliers are in Montgomery form. Subset products are
// ordinary residues, since every multiply divides by 2^32 exactly once.
template<size_t width>
static void products(const Factors& factors, const std::array<unsigned, width>& bits,
                     uint32_t prime, uint32_t neg_inverse, uint32_t initial,
                     std::array<uint32_t, 1U << width>& values) {
    values[0] = initial;
    size_t count = 1;
    for (unsigned bit : bits) {
        const uint64_t factor = factors[bit] % prime;
        const uint64_t multiplier = (factor << 32) % prime;
        for (size_t i = 0; i < count; ++i) {
            const uint64_t product = values[i]*multiplier;
            const uint32_t correction = uint32_t(product)*neg_inverse;
            // Both operands are below prime, so the quotient is below 2p.
            const uint32_t reduced = (product + uint64_t(correction)*prime) >> 32;
            values[count+i] = reduced >= prime ? reduced-prime : reduced;
        }
        count *= 2;
    }
}

static uint64_t eliminate(uint32_t prime, const Factors& factors,
                          std::vector<uint8_t>& survivors) {
    static const auto row_labels = label_parts(row_bits);
    static const auto column_labels = label_parts(column_bits);
    uint32_t inverse = 1;
    for (unsigned i = 0; i < 5; ++i) inverse *= 2U - prime*inverse;

    // If A is the full row product, a hit has A/h_row = -2^m A h_column.
    // The left value uses the complement of the row subset.
    std::array<uint32_t, rows> left;
    std::array<uint32_t, columns> right;
    products(factors, row_bits, prime, -inverse, 1, left);
    const uint32_t target = prime - uint64_t(scale(prime))*left.back() % prime;
    products(factors, column_bits, prime, -inverse, target, right);

    // Counting sort by low 12 bits. A 64-bit mask in each bucket rejects
    // most misses on the next six bits. Confirm the full residue for every hit.
    constexpr uint32_t mask = rows - 1;
    std::array<uint64_t, rows> present{};
    std::array<uint16_t, rows+1> begin{};
    std::array<uint16_t, rows> indices;
    for (uint32_t value : left) {
        ++begin[value & mask];
        present[value & mask] |= uint64_t{1} << ((value >> 12) & 63);
    }
    for (size_t i = 1; i <= rows; ++i) begin[i] += begin[i-1];
    for (size_t i = 0; i < rows; ++i)
        indices[--begin[left[i] & mask]] = i;

    uint64_t hits = 0;
    for (size_t column = 0; column < columns; ++column) {
        const uint32_t value = right[column];
        const uint32_t bucket = value & mask;
        if (!(present[bucket] & (uint64_t{1} << ((value >> 12) & 63)))) continue;
        for (size_t i = begin[bucket]; i < begin[bucket+1]; ++i) {
            const uint32_t row = indices[i];
            if (left[row] != value) continue;
            const uint32_t label = row_labels[row ^ mask] | column_labels[column];
            survivors[label >> 3] &= ~(1U << (label & 7));
            ++hits;
        }
    }
    return hits;
}

int main(int argc, char** argv) try {
    if (argc != 2) throw std::invalid_argument("expected inclusive trial limit");
    const std::string_view arg(argv[1]);
    uint32_t limit = 0;
    const auto parsed = std::from_chars(arg.begin(), arg.end(), limit);
    if (parsed.ec != std::errc() || parsed.ptr != arg.end() || limit > max_limit)
        throw std::invalid_argument("limit must be between 0 and 4194304");

    const auto factors = family();
    std::vector<bool> composite(limit+1);
    for (uint32_t p = 2; p*p <= limit; ++p) {
        if (composite[p]) continue;
        for (uint32_t multiple = p*p; multiple <= limit; multiple += p)
            composite[multiple] = true;
    }
    uint32_t primes = 0;
    uint64_t incidences = 0;
    std::vector<uint8_t> survivors(rows*columns/8, 0xff);
    for (uint32_t prime = 13; prime <= limit; prime += 2) {
        if (composite[prime]) continue;
        ++primes;
        incidences += eliminate(prime, factors, survivors);
    }
    std::cerr << primes << ' ' << incidences << '\n';
    std::cout.write(reinterpret_cast<const char*>(survivors.data()), survivors.size());
    std::cout.flush();
    if (!std::cout) throw std::runtime_error("bitmap output failed");
    return 0;
} catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
}
