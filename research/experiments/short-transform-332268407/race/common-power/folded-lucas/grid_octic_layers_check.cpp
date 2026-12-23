// Independent odd-only segmented sieve and octic root check, one thread on macOS.
// clang++ -std=c++17 -O3 grid_octic_layers_check.cpp -o /tmp/octic_layers_check
// nice -n 19 /usr/bin/time -l /tmp/octic_layers_check
#include <CommonCrypto/CommonDigest.h>
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <numeric>
#include <vector>

#ifdef NDEBUG
#error "Enable the per-root checks"
#endif

using u32 = uint32_t;
using u64 = uint64_t;
constexpr u32 first = 134217731, last = 536838145, step = 14;
constexpr u32 count = 1 + (last - first) / step;
constexpr u32 exponent = 41524074;
constexpr u32 layer = 16320u * 32767;
constexpr u32 limit = 8 * layer;
static_assert(count == 28758602 && first + step * (count - 1) == last);
static_assert(limit == 4278059520u);
static_assert(u64(limit) * limit + limit + 88 <= UINT64_MAX);

std::vector<uint8_t> mask(count, 1);
u32 classOne = 0, classSeven = 0, allPrimes = 0;

struct Field {
    u32 p, odd, shift, initial = 0;
    u64 reciprocal;

    // The high word estimates floor(x/p) exactly or one low for these odd p.
    u32 reduce(u64 x) const {
        const u64 quotient = (static_cast<__uint128_t>(x) * reciprocal) >> 64;
        const u64 r = x - p * quotient;
        return r >= p ? r - p : r;
    }

    u32 sum(u32 a, u32 b) const {
        const u64 x = u64(a) + b;
        return x >= p ? x - p : x;
    }

    u32 product(u32 a, u32 b) const {
        return reduce(u64(a) * b);
    }

    u32 power(u32 a, u32 e) const {
        u32 ans = 1;
        while (e) {
            if (e & 1) ans = product(ans, a);
            a = product(a, a);
            e >>= 1;
        }
        return ans;
    }

    explicit Field(u32 modulus) : p(modulus), reciprocal(UINT64_MAX / modulus) {
        shift = __builtin_ctz(p - 1);
        odd = (p - 1) >> shift;
        if (shift == 1) return;
        // Here p = 1 mod 48, so 2 and 3 are squares.
        for (u32 z = 5; z < p; z += 2) {
            initial = power(z, odd);
            u32 k = initial;
            for (u32 s = 1; s < shift; ++s) k = product(k, k);
            if (k == p - 1) return;
        }
        assert(false);
    }

    // Tonelli-Shanks, reusing the same nonresidue for all six square roots.
    u32 root(u32 n) const {
        assert(n);
        if (shift == 1) return power(n, (p + 1) / 4);
        u32 x = power(n, odd / 2);
        u32 t = product(product(x, x), n);
        x = product(x, n);
        u32 c = initial, m = shift;
        while (t != 1) {
            u32 i = 0, k = t;
            while (k != 1) {
                k = product(k, k);
                ++i;
                assert(i < m);
            }
            u32 b = c;
            for (u32 h = i + 1; h < m; ++h) b = product(b, b);
            c = product(b, b);
            x = product(x, b);
            t = product(t, c);
            m = i;
        }
        return x;
    }

    u32 octic(u32 t) const {
        u32 n = 28;
        for (int coeff : {-64, 88, -96, 58, -8, 0, 0, 1}) {
            n = reduce(u64(n) * t + (int64_t(p) + coeff));
        }
        return n;
    }
};

void visit(u32 p) {
    ++allPrimes;
    if (p <= 7 || (p % 48 != 1 && p % 48 != 7)) return;
    if (p % 48 == 1) ++classOne;
    else ++classSeven;

    Field f(p);
    const u32 sqrt2 = f.root(2), delta = f.root(p - 3);
    const u32 twoPower = f.power(2, exponent);
    const u32 base = f.product(twoPower, first);
    const u32 slope = f.product(twoPower, step);
    std::array<u32, 4> ratio, divisor, prefix;
    u32 total = slope;
    size_t i = 0;
    for (u32 s : {sqrt2, p - sqrt2}) {
        for (u32 d : {delta, p - delta}) {
            const u32 twice = f.product(s, 1 + d);
            ratio[i] = (u64(twice) + (twice % 2) * p) / 2;
            divisor[i] = f.sum(ratio[i], p - 2);
            prefix[i] = total;
            total = f.product(total, divisor[i]);
            ++i;
        }
    }
    // Invert slope and four quadratic denominators by one Fermat power.
    assert(total);
    u32 inverse = f.power(total, p - 2);
    std::array<u32, 4> reciprocal;
    while (i) {
        --i;
        reciprocal[i] = f.product(inverse, prefix[i]);
        inverse = f.product(inverse, divisor[i]);
    }
    assert(f.product(inverse, slope) == 1);

    std::array<u32, 8> offsets;
    size_t size = 0;
    for (i = 0; i < ratio.size(); ++i) {
        const u32 r = ratio[i];
        const u32 w = f.root(f.reduce(u64(f.product(r, r)) + p - r + 2));
        for (u32 sign : {w, p - w}) {
            const u32 t = f.product(f.sum(r, sign), reciprocal[i]);
            const u32 j = f.product(f.sum(t, p - base), inverse);
            const u32 rebuilt = f.product(twoPower, f.reduce(first + u64(step) * j));
            assert(t == rebuilt && f.octic(rebuilt) == 0);
            for (size_t h = 0; h < size; ++h) assert(offsets[h] != j);
            offsets[size++] = j;
            for (u64 k = j; k < count; k += p) mask[k] = 0;
        }
    }
    assert(size == 8);
}

void report(u32 top) {
    unsigned char digest[CC_SHA256_DIGEST_LENGTH];
    CC_SHA256(mask.data(), count, digest);
    const u32 survivors = std::accumulate(mask.begin(), mask.end(), 0u);
    std::printf("upper=%u all_primes=%u class1=%u class7=%u eligible=%u survivors=%u sha256=",
                top, allPrimes, classOne, classSeven, classOne + classSeven, survivors);
    for (unsigned char c : digest) std::printf("%02x", unsigned(c));
    std::puts("");
    std::fflush(stdout);
}

int main() {
    std::vector<u32> primes;
    for (u32 p = 3; u64(p) * p <= limit; p += 2) {
        bool prime = true;
        for (u32 d : primes) {
            if (d * d > p) break;
            if (p % d == 0) {
                prime = false;
                break;
            }
        }
        if (prime) primes.push_back(p);
    }
    visit(2);
    constexpr u32 block = 1 << 17;
    std::array<unsigned char, block> flags;
    u64 lo = 3;
    for (u32 end : {1048575u, layer, last, 2 * layer, 3 * layer, 4 * layer,
                    5 * layer, 6 * layer, 7 * layer, limit}) {
        while (lo <= end) {
            const u32 n = std::min<u64>(block, 1 + (end - lo) / 2);
            const u64 high = lo + 2 * (n - 1);
            std::fill_n(flags.begin(), n, 1);
            for (u32 p : primes) {
                if (u64(p) * p > high) break;
                u64 start = std::max(u64(p) * p, (lo + p - 1) / p * p);
                if (start % 2 == 0) start += p;
                for (u64 j = (start - lo) / 2; j < n; j += p) flags[j] = 0;
            }
            for (u32 j = 0; j < n; ++j) {
                if (flags[j]) visit(lo + 2 * j);
            }
            lo = high + 2;
        }
        report(end);
    }
}
