// Dense Proth trial exclusions. Produce the first-power mask and every square root.
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <ctime>
#include <utility>
#include <vector>

using Int = std::int64_t;
using Wide = __int128;
constexpr Int q = 332192812;
constexpr Int width = 1 << 27;
constexpr Int limit = 71582789;

static Int two_power(Int modulus) {
    static_assert((1 << 28) <= q && q < (1 << 29));
    Int x = 1;
    for (int bit = 28; bit >= 0; --bit) {
        Wide square = Wide(x) * x;
        if ((q >> bit) & 1) square *= 2;
        x = square % modulus;
    }
    return x;
}

static Int inverse(Int x, Int modulus) {
    Int y = modulus, a = 1, b = 0;
    while (y) {
        const Int quotient = x / y;
        const Int remainder = x - y * quotient, coefficient = a - b * quotient;
        x = y;
        y = remainder;
        a = b;
        b = coefficient;
    }
    assert(x == 1);
    return a < 0 ? a + modulus : a;
}

// A mismatch between two nonzero characters proves p*N_j is nonsquare.
struct Witness {
    Int r;
    std::vector<signed char> character, values;

    explicit Witness(Int prime) : r(prime), character(r, -1), values(r) {
        character[0] = 0;
        for (Int x = 1; x < r; ++x) character[x * x % r] = 1;
        const Int power = two_power(r);
        for (Int j = 0; j < r; ++j)
            values[j] = character[(1 + power * (1 + 30 * j)) % r];
    }

    bool excludes(Int p, Int j) const {
        return character[p % r] * values[j % r] == -1;
    }
};

int main() {
    const auto begin = std::clock();
    std::vector<bool> composite(limit / 2 + 1);
    for (Int p = 3; p * p <= limit; p += 2)
        if (!composite[p / 2])
            for (Int n = p * p; n <= limit; n += 2 * p)
                composite[n / 2] = true;
    std::vector<Witness> witnesses;
    for (Int r = 7; r < 512; r += 2)
        if (!composite[r / 2]) witnesses.emplace_back(r);

    std::vector<unsigned char> keep(width / 8, 255);
    std::vector<std::pair<Int, Int>> roots;
    Int primes = 3, tested = 0, largest = 0, first_powers = 0, square_hits = 0;
    assert(two_power(120) == 16);
    for (Int p = 7; p <= limit; p += 2) {
        if (composite[p / 2]) continue;
        ++primes;
        const Int modulus = p * p;
        const Int power = two_power(modulus);
        const Int slope = (30 * power) % modulus;
        Int next = Wide(modulus - 1 - power) * inverse(slope, modulus) % modulus;
        assert((1 + Wide(power) * (1 + 30 * next)) % modulus == 0);
        const Int root = next % p;
        assert((1 + (power % p) * (1 + 30 * root)) % p == 0);
        if (next < width) roots.emplace_back(p, next);
        const bool possible = p % 120 == 17 || p % 120 == 113;
        for (Int j = root; j < width; j += p) {
            if (possible) {
                ++tested;
                bool found = false;
                for (const auto& row : witnesses) {
                    if (!row.excludes(p, j)) continue;
                    if (row.r > largest) largest = row.r;
                    found = true;
                    break;
                }
                assert(found);
            }
            if (j == next) {
                ++square_hits;
                next += modulus;
            } else {
                ++first_powers;
                keep[j / 8] &= ~(1u << (j % 8));
            }
        }
    }
    assert(primes == 4205683);
    assert(first_powers == 278125784 && square_hits == 6863460);
    assert(tested == 20417765 && largest == 127);
    std::fprintf(stderr, "Primes, first powers, square incidences %lld %lld %lld\n",
        (long long)primes, (long long)first_powers, (long long)square_hits);
    std::fprintf(stderr, "Witness checks and largest witness %lld %lld\n",
        (long long)tested, (long long)largest);
    std::fprintf(stderr, "Native CPU seconds %.3f\n", double(std::clock() - begin) / CLOCKS_PER_SEC);
    if (std::fwrite(keep.data(), 1, keep.size(), stdout) != keep.size()) return 1;
    for (const auto& [p, j] : roots)
        std::printf("%lld %lld\n", (long long)p, (long long)j);
}
