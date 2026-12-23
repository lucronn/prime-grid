// Independent odd-only sieve of the Proth grid extension. One thread on macOS.
// Build with clang++ -O3 -std=c++17 grid_circle_verify.cpp -o /tmp/grid-circle-verify
// Supply principal_onenorm.norm_mask() directly as subprocess input. Standard
// output is the sorted little-endian <IQ stream. Counts and hashes go to stderr.
#include <CommonCrypto/CommonDigest.h>
#include <algorithm>
#include <cassert>
#include <cinttypes>
#include <cstdint>
#include <cstdio>
#include <ctime>
#include <string>
#include <vector>

#ifdef NDEBUG
#error "Arithmetic and input checks must be enabled."
#endif

using Word = std::uint64_t;
using Bytes = std::vector<std::uint8_t>;
constexpr unsigned exponent = 332'192'807;
constexpr unsigned labels = 1U << 26;
constexpr Word previous_top = 64ULL * 8193 * 32768 + 536'838'145;
#if defined(RADIAL_GRID)
// Supply grid_straight_transfer.remaining_mask() for the fivefold extension.
constexpr Word lower = previous_top + 16ULL * (658 + 296 * 32767);
constexpr Word upper = lower + 250ULL * (1U << 19);
constexpr unsigned eligible = 4'790'479;
constexpr char input_hash[] = "7583f9be9061dbc607bb0dc89dd76158093cf9458190ef11f1af7e955292a423";
#elif defined(STRAIGHT_GRID)
// Supply grid_circle_overlay.remaining_mask() for the next sixteen layers.
constexpr Word lower = previous_top;
constexpr Word upper = lower + 16ULL * (658 + 296 * 32767);
constexpr unsigned eligible = 4'792'240;
constexpr char input_hash[] = "8e222702259ce1c5dfd178dfd34a5e632b573e977295b1c49c3e040cadaf331e";
#else
constexpr Word lower = 17'188'351'453;
constexpr Word upper = previous_top;
constexpr unsigned eligible = 4'798'529;
constexpr char input_hash[] = "9f3f9918e40cec29a753608a66fbaeba400a0c37fd95edfb9abde61b32165868";
#endif
static_assert(previous_top == 17'718'804'481 && lower % 2 && upper % 2);
static_assert(3ULL * labels < lower && upper < (1ULL << 35));

std::string digest(const Bytes& data) {
    assert(data.size() <= UINT32_MAX);
    unsigned char hash[CC_SHA256_DIGEST_LENGTH];
    CC_SHA256(data.data(), static_cast<CC_LONG>(data.size()), hash);
    std::string result;
    for (unsigned char b : hash) {
        constexpr char hex[] = "0123456789abcdef";
        result += hex[b >> 4];
        result += hex[b & 15];
    }
    return result;
}

unsigned population(const Bytes& mask) {
    unsigned count = 0;
    for (auto b : mask) count += __builtin_popcount(b);
    return count;
}

std::vector<unsigned> base_primes() {
    constexpr unsigned limit = 134'200;
    static_assert(Word(limit) * limit > upper);
    Bytes composite(limit + 1);
    std::vector<unsigned> primes;
    for (unsigned p = 3; p <= limit; p += 2) {
        if (composite[p]) continue;
        primes.push_back(p);
        for (Word j = Word(p) * p; j <= limit; j += 2 * p) composite[j] = 1;
    }
    return primes;
}

Word multiply(Word a, Word b, Word q) {
    return (static_cast<__uint128_t>(a) * b) % q;
}

// Reading a set bit appends one modular halving after squaring.
Word inverse_power(Word q) {
    Word residue = 1;
    for (unsigned bit = 1U << 28; bit; bit >>= 1) {
        residue = multiply(residue, residue, q);
        if (exponent & bit) residue = (residue + (residue & 1) * q) / 2;
    }
    return residue;
}

// Independently evaluate positive powers from least significant bit first.
Word positive_power(Word q) {
    Word residue = 1, power = 2;
    for (unsigned e = exponent; e; e >>= 1) {
        if (e & 1) residue = multiply(residue, power, q);
        power = multiply(power, power, q);
    }
    return residue;
}

void append(Bytes& pairs, Word value, unsigned width) {
    for (unsigned j = 0; j < width; ++j) {
        pairs.push_back(static_cast<std::uint8_t>(value));
        value >>= 8;
    }
    assert(!value);
}

int main() {
    const auto start = std::clock();
    Bytes original(labels / 8);
    if (std::fread(original.data(), 1, original.size(), stdin) != original.size()
        || std::fgetc(stdin) != EOF || std::ferror(stdin)) {
        std::fprintf(stderr, "Expected exactly %zu packed mask bytes\n", original.size());
        return 1;
    }
    assert(population(original) == eligible);
    assert(digest(original) == input_hash);
    Bytes remaining = original, pairs;
    const auto primes = base_primes();
    constexpr Word block = 1 << 19;
    Bytes composite(block);
    Word count = 0, sum = 0, in_range = 0;
    for (Word first = lower + 2; first <= upper; first += 2 * block) {
        const Word length = std::min(block, (upper - first) / 2 + 1);
        std::fill(composite.begin(), composite.begin() + length, 0);
        for (Word p : primes) {
            if (p * p > upper) break;
            Word multiple = (first + p - 1) / p * p;
            if (!(multiple & 1)) multiple += p;
            for (Word i = (multiple - first) / 2; i < length; i += p) composite[i] = 1;
        }
        for (Word i = 0; i < length; ++i) {
            if (composite[i]) continue;
            const Word q = first + 2 * i;
            ++count;
            sum += q;
            const Word k = q - inverse_power(q);
            if (k % 3 != 2 || k >= 3ULL * labels) continue;
            ++in_range;
            const unsigned t = static_cast<unsigned>((k - 2) / 3);
            const unsigned bit = 1U << (t % 8);
            if (!(original[t / 8] & bit)) continue;
            assert(multiply(k, positive_power(q), q) == q - 1);
            append(pairs, t, 4);
            append(pairs, q, 8);
            remaining[t / 8] &= ~bit;
        }
    }
    const unsigned survivors = population(remaining);
    std::fprintf(stderr, "primes %" PRIu64 " sum %" PRIu64 " in_range %" PRIu64 "\n",
                 count, sum, in_range);
    std::fprintf(stderr, "pairs %zu distinct %u remaining %u\n",
                 pairs.size() / 12, eligible - survivors, survivors);
    std::fprintf(stderr, "pair SHA-256 %s\nmask SHA-256 %s\n",
                 digest(pairs).c_str(), digest(remaining).c_str());
    std::fprintf(stderr, "CPU seconds %.3f\n", double(std::clock()-start) / CLOCKS_PER_SEC);
    if (std::fwrite(pairs.data(), 1, pairs.size(), stdout) != pairs.size()) return 1;
    return std::fflush(stdout) != 0;
}
