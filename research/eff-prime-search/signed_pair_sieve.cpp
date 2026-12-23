// Sieve k*2^n - 1 and k*2^n + 1 together. One uint32_t per candidate
// records its smallest prime factor through the bound, or 0 if unresolved.
// Build with clang++ -O3 -std=c++20 signed_pair_sieve.cpp -lz -o signed_pair_sieve
#include <algorithm>
#include <bit>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <stdexcept>
#include <string_view>
#include <vector>
#include <zlib.h>

using Word = uint32_t;
using Wide = uint64_t;
using Clock = std::chrono::steady_clock;
namespace fs = std::filesystem;

constexpr Word exponent = 332192807;
constexpr Word count = 1u << 24;
constexpr Word bound = 1u << 26;
static_assert(std::endian::native == std::endian::little);
static_assert(exponent > std::bit_width(bound));

struct Screen {
    std::vector<Word> least;
    Word prime_count = 0;
};

// Left-to-right binary powering with base 1/2. Halve an odd residue
// by adding q first. No target-sized integer enters this calculation.
Word inverse_power(Word n, Word q) {
    Word r = 1;
    for (Word bit = std::bit_floor(n); bit; bit >>= 1) {
        r = Wide(r) * r % q;
        if (n & bit) r = (r + (r & 1u) * q) / 2;
    }
    return r;
}

Screen sieve(Word n, Word width, Word limit) {
    if (!std::has_single_bit(width) || width < 2 || n <= Word(std::bit_width(limit)))
        throw std::invalid_argument("need an even power of two width and proper factors");
    Screen result{std::vector<Word>(width)};
    std::vector<bool> composite(limit / 2 + 1);
    for (Word q = 3; q <= limit; q += 2) {
        if (composite[q / 2]) continue;
        ++result.prime_count;
        for (Wide j = Wide(q) * q; j <= limit; j += 2 * q) composite[j / 2] = true;

        // Signed multiplier u = 2*i + 1 - width. Solve u = -2^(-n) mod q.
        // The negative half represents |u|*2^n-1, the positive half |u|*2^n+1.
        Wide twice = Wide(width) - 1 + q - inverse_power(n, q);
        if (twice & 1) twice += q;
        const Word first = (twice / 2) % q;
        for (Word i = first; i < width; i += q)
            if (!result.least[i]) result.least[i] = q;
    }
    return result;
}

// Check both signs against actual integers, including M13, M17 and 65537.
void small_controls() {
    Word primes = 0, composites = 0;
    for (Word n = 13; n <= 18; ++n) {
        constexpr Word width = 256;
        auto result = sieve(n, width, 1u << ((n + 9) / 2));
        for (Word i = 0; i < width; ++i) {
            const int64_t u = 2 * int64_t(i) + 1 - width;
            const int64_t signed_value = u * (1LL << n) + 1;
            const Word value = signed_value < 0 ? -signed_value : signed_value;
            Word q = 3;
            while (q * q <= value && value % q) q += 2;
            const Word factor = q * q <= value ? q : 0;
            if (result.least[i] != factor) throw std::runtime_error("small control failed");
            if (factor) ++composites;
            else ++primes;
        }
    }
    std::printf("controls primes=%u composites=%u\n", primes, composites);
}

// Independent audit. Use positive powers of 2, an extended Euclidean
// inverse, and two separate progressions in positive k, one per sign.
Word positive_power(Word n, Word q) {
    Wide base = 2, r = 1;
    while (n) {
        if (n & 1) r = r * base % q;
        base = base * base % q;
        n >>= 1;
    }
    return r;
}

Word inverse(Word a, Word q) {
    int64_t r = q, next = a, v = 0, w = 1;
    while (next) {
        const int64_t quotient = r / next;
        const int64_t remainder = r % next;
        const int64_t new_w = v - quotient * w;
        r = next;
        next = remainder;
        v = w;
        w = new_w;
    }
    if (r != 1) throw std::runtime_error("missing modular inverse");
    return v < 0 ? v + q : v;
}

void audit(const std::vector<Word>& least) {
    std::vector<bool> composite(bound + 1);
    for (Word i = 2; i * i <= bound; ++i) {
        if (composite[i]) continue;
        for (Word j = i * i; j <= bound; j += i) composite[j] = true;
    }
    Word prime_count = 0, matches = 0;
    for (Word q = 3; q <= bound; q += 2) {
        if (composite[q]) continue;
        ++prime_count;
        const Word power = positive_power(exponent, q);
        const Word r = inverse(power, q);
        if (Wide(r) * power % q != 1) throw std::runtime_error("inverse check failed");
        for (int sign : {-1, 1}) {
            Word k = sign == -1 ? r : q - r;
            if (!(k & 1)) k += q;
            for (; k < count; k += 2 * q) {
                const Word i = sign == -1 ? (count - 1 - k) / 2 : (count - 1 + k) / 2;
                if (least[i] == 0 || least[i] > q)
                    throw std::runtime_error("missing divisor or nonminimal witness");
                if (least[i] == q) {
                    if ((int64_t(power) * k + sign) % q != 0)
                        throw std::runtime_error("bad factor certificate");
                    ++matches;
                }
            }
        }
    }
    // Each q occurs at most once per slot. Equality checks every nonzero
    // entry, including spurious entries at candidates with no small factor.
    if (matches != count - std::count(least.begin(), least.end(), 0u))
        throw std::runtime_error("unverified factor entries");
    std::printf("audit odd_primes=%u verified_divisors=%u\n", prime_count, matches);
}

void save(const fs::path& path, const std::vector<Word>& least) {
    if (fs::exists(path)) throw std::runtime_error("output exists");
    gzFile file = gzopen(path.c_str(), "wb1x");
    if (!file) throw std::runtime_error("cannot create output");
    const int bytes = count * sizeof(Word);
    const int written = gzwrite(file, least.data(), bytes);
    const int status = gzclose(file);
    if (written != bytes || status != Z_OK) throw std::runtime_error("incomplete output");
}

std::vector<Word> read_back(const fs::path& path) {
    std::vector<Word> least(count);
    gzFile file = gzopen(path.c_str(), "rb");
    if (!file) throw std::runtime_error("cannot open input");
    const int bytes = count * sizeof(Word);
    const int got = gzread(file, least.data(), bytes);
    const bool finished = gzgetc(file) == -1 && gzeof(file);
    const int status = gzclose(file);
    if (got != bytes || !finished || status != Z_OK) throw std::runtime_error("invalid input");
    return least;
}

int main(int argc, char** argv) try {
    if (argc != 3) throw std::invalid_argument("use sieve or verify followed by factors.u32.gz");
    const std::string_view mode(argv[1]);
    const fs::path path(argv[2]);
    std::setvbuf(stdout, nullptr, _IONBF, 0);
    small_controls();
    std::printf("n=%u bound=%u total=%u\n", exponent, bound, count);
    if (mode == "sieve") {
        const auto start = Clock::now();
        const auto result = sieve(exponent, count, bound);
        const auto elapsed = std::chrono::duration<double>(Clock::now() - start);
        std::printf("sieve_seconds=%.6f odd_primes=%u\n", elapsed.count(), result.prime_count);
        save(path, result.least);
    } else if (mode != "verify") {
        throw std::invalid_argument("expected sieve or verify");
    }
    const auto least = read_back(path);
    audit(least);
    for (int sign : {-1, 1}) {
        const Word start = sign == -1 ? 0 : count / 2;
        const auto begin = least.begin() + start;
        const Word survivors = std::count(begin, begin + count / 2, 0u);
        std::printf("sign=%+d eliminated=%u survivors=%u\n", sign, count / 2 - survivors, survivors);
    }
    // k=1 on the minus side is M_n. Since 31 divides n, M_31 divides M_n.
    // Keep this out-of-range certificate separate from the bounded sieve.
    static_assert(exponent % 31 == 0);
    constexpr Word divisor = (1u << 31) - 1;
    if (positive_power(exponent, divisor) != 1 || least[count / 2 - 1] != 0)
        throw std::runtime_error("M31 certificate mismatch");
    std::printf("additional_composite k=1 sign=-1 divisor=%u\n", divisor);
} catch (const std::exception& ex) {
    std::fprintf(stderr, "error: %s\n", ex.what());
    return 1;
}
