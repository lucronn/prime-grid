// Recover the outer 64-bit words of a Mersenne modular square from five
// diagonals. The caller must supply the complete canonical input residue.
#include <gmpxx.h>

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <optional>
#include <stdexcept>
#include <vector>

namespace {
using Wide = unsigned __int128;
using Big = mpz_class;
using Clock = std::chrono::steady_clock;
static_assert(GMP_NUMB_BITS == 64 && sizeof(unsigned long) == 8);

void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

struct Words {
    unsigned long high;
    unsigned long low;
    bool operator==(const Words&) const = default;
};

Big integer(Wide x) {
    return (Big(static_cast<unsigned long>(x >> 64)) << 64) + static_cast<unsigned long>(x);
}

// Coefficient of B^s in X^2 before carry, B = 2^64. Each half sum
// has at most ceil(2e9/64) terms, so both fit comfortably in Wide.
Big diagonal(mp_srcptr x, long n, long s) {
    const long begin = std::max(0L, s - n + 1);
    const long end = std::min(n, (s + 1) / 2);
    Wide lo = 0, hi = 0;
    for (long i = begin; i < end; ++i) {
        Wide product = Wide(x[i]) * x[s-i];
        lo += static_cast<uint64_t>(product);
        hi += product >> 64;
    }
    Big sum = (integer(hi) << 65) + (integer(lo) << 1);
    if (s % 2 == 0 && s/2 < n) sum += integer(Wide(x[s/2]) * x[s/2]);
    return sum;
}

// S = a*X^2 mod M, M = 2^p-1. If Q is the reduction quotient,
// S mod 2^64 = a*X^2 + Q mod 2^64, and S/M = frac(a*X^2/M).
// Bound the latter division in units of 2^-256, up to an unknown
// integer multiple of 2^64. Never guess a carry near a boundary.
std::optional<Words> project(const Big& x, long p, unsigned a) {
    if (!x) return Words{0, 0};
    const long n = mpz_size(x.get_mpz_t());
    const long k = p / 64;
    const long first = k - 3;
    Big middle = 0;
    for (long s = first; s <= k+1; ++s) {
        middle += diagonal(mpz_limbs_read(x.get_mpz_t()), n, s) << (256 + 64*s - p);
    }
    // Higher diagonals contribute multiples of 2^64 to X^2/2^p.
    // Lower ones sum to < n*(B-1)^2*(B^first-1)/(B-1) < n*B^(first+1).
    const Big omitted = Big(n) << (256 + 64*(first+1) - p);
    // The next term is (X/2^p)^2. Truncate X/2^p after 128 bits.
    // The rest of the geometric series is below 1/(2^p-1).
    const Big z = x >> (p-128);
    const Big lower = a * (middle + z*z);
    const Big upper = a * (middle + omitted + (z+1)*(z+1) + 2);
    const Big bin = lower >> 192;
    if (bin != (upper >> 192)) return std::nullopt;
    const Big quotient = bin >> 64;
    const unsigned long low = a * x.get_ui() * x.get_ui() + quotient.get_ui();
    return Words{bin.get_ui(), low};
}

Big full(const Big& x, const Big& modulus, long p, unsigned a) {
    Big product = x*x;
    product *= a;
    Big high = product >> p;
    mpz_fdiv_r_2exp(product.get_mpz_t(), product.get_mpz_t(), p);
    product += high;
    while (product >= modulus) product -= modulus;
    return product;
}

Words outside(const Big& s, long p) {
    Big top = s >> (p-64);
    return {top.get_ui(), s.get_ui()};
}

void controls() {
    gmp_randclass random(gmp_randinit_mt);
    random.seed(332268407UL);
    unsigned exact = 0, fallback = 0;
    for (long p = 256; p < 512; ++p) {
        const Big m = (Big(1) << p) - 1;
        std::vector<Big> values = {0, 1, m-1, m-2, m/2, m/3, m/7, Big(1) << (p-1)};
        for (int i = 0; i < 16; ++i) values.push_back(random.get_z_range(m));
        for (const Big& x : values) {
            for (unsigned a : {1U, 3U}) {
                const Big reference = (a*x*x) % m;
                auto result = project(x, p, a);
                if (result) {
                    require(*result == outside(reference, p), "incorrect projected words");
                    ++exact;
                } else {
                    require(full(x, m, p, a) == reference, "incorrect fallback");
                    ++fallback;
                }
            }
        }
    }
    require(exact > 8000 && fallback > 0, "missing control cases");
    std::cout << "controls exact=" << exact << " fallback=" << fallback << '\n';
}

Big read_value(const char* path, long p) {
    std::vector<unsigned char> data((p+7)/8);
    std::ifstream input(path, std::ios::binary);
    require(input.read(reinterpret_cast<char*>(data.data()), data.size()) && input.peek() == EOF,
            "expected a fixed-width big-endian residue");
    Big x;
    mpz_import(x.get_mpz_t(), data.size(), 1, 1, 0, 0, data.data());
    return x;
}
}

int main(int argc, char** argv) try {
    if (argc == 1) {
        controls();
        return 0;
    }
    require(argc == 4 || argc == 5, "usage: square-projection p 1|3 input.bin [expected.bin]");
    const long p = std::stol(argv[1]);
    const long a = std::stol(argv[2]);
    require(p >= 256 && p <= 2000000000 && (a == 1 || a == 3), "unsupported square");
    const Big m = (Big(1) << p) - 1;
    const Big x = read_value(argv[3], p);
    require(x < m, "noncanonical residue");
    auto start = Clock::now();
    auto words = project(x, p, a);
    const auto projected = Clock::now();
    const bool fallback = !words;
    if (argc == 5 || fallback) {
        const Big result = full(x, m, p, a);
        const auto finished = Clock::now();
        if (argc == 5) require(result == read_value(argv[4], p), "full square differs from reference");
        const auto expected = outside(result, p);
        if (words) require(*words == expected, "projection mismatch");
        words = expected;
        std::printf("full_ms=%.6f ", std::chrono::duration<double, std::milli>(finished-projected).count());
    }
    std::printf("project_ms=%.6f high=%016lX low=%016lX fallback=%d\n",
                std::chrono::duration<double, std::milli>(projected-start).count(),
                words->high, words->low, fallback);
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
