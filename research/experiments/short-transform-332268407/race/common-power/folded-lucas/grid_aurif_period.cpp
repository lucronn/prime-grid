// List every prime past the viewer whose two grid periods have a small LCM.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <ctime>
#include <vector>

namespace {
using u64 = std::uint64_t;
using u32 = std::uint32_t;
using wide = __uint128_t;

constexpr u32 step = 6250;
constexpr u32 start = 536838145 / step + 1;
constexpr u32 stop = 160000000;  // exclusive, q <= 10^12
constexpr u32 cap = 8267;
constexpr u32 block = 1 << 19;

// Keep residues scaled by R = 2^64 during ordinary binary powering.
struct Powers {
    const u64 q;
    const u64 one;
    u64 inverse = 1;

    explicit Powers(u64 prime) : q(prime), one((~u64(0)) % q + 1) {
        for (int i = 0; i < 6; ++i) inverse *= 2 - q*inverse;
        assert(q*inverse == 1);
    }

    u64 multiply(u64 x, u64 y) const {
        const wide product = wide(x)*y;
        const u64 correction = -u64(product)*inverse;
        // q < 2^40, so the addition fits in 128 bits.
        const u64 value = (product + wide(correction)*q) >> 64;
        return value < q ? value : value-q;
    }

    bool returns_one(u64 base, u64 exponent) const {
        u64 value = one;
        u64 factor = base*one % q;
        while (exponent) {
            if (exponent & 1) value = multiply(value, factor);
            exponent >>= 1;
            if (exponent) factor = multiply(factor, factor);
        }
        return value == one;
    }

    bool period(u64 h) const {
        return returns_one(2, 6250*h) && returns_one(5, 3125*h);
    }
};

struct Strike {
    u32 first;
    u32 stride;
};

std::vector<Strike> sieve_strides(std::vector<u32>& small_primes) {
    // For p coprime to 6250, the progression is composite when
    // k = (j*p-1)/6250 mod p, where j*p = 1 mod 6250.
    std::array<u32, step> inverse{};
    for (u32 i = 1; i < step; ++i) {
        if (i%2 == 0 || i%5 == 0) continue;
        u32 j = 1;
        while (j*i % step != 1) ++j;
        inverse[i] = j;
    }
    constexpr u32 bound = 1000000;
    std::vector<bool> composite(bound+1);
    std::vector<Strike> strikes;
    for (u32 p = 2; p <= bound; ++p) {
        if (composite[p]) continue;
        if (p <= bound/p)
            for (u32 j = p*p; j <= bound; j += p) composite[j] = true;
        if (p <= cap) small_primes.push_back(p);
        if (p == 2 || p == 5) continue;
        const u64 multiple = u64(inverse[p%step])*p;
        assert(multiple%step == 1);
        u32 first = (multiple-1)/step;
        if (first < start) first += (start-first+p-1)/p*p;
        strikes.push_back({first, p});
    }
    return strikes;
}

u32 joint_period(u32 k, u32 allowed, const std::vector<u32>& primes) {
    const Powers powers(u64(step)*k+1);
    // Every period at most cap dividing k divides gcd(k,lcm(1,...,cap)).
    // If this smaller exponent fails, no individual divisor need be tested.
    if (allowed != k && !powers.period(allowed)) return 0;
    u32 remaining = allowed;
    std::array<u32, 10> divisors{};
    int count = 0;
    for (u32 p : primes) {
        if (p*p > remaining) break;
        if (remaining%p) continue;
        divisors[count++] = p;
        do remaining /= p; while (remaining%p == 0);
    }
    if (remaining > 1) divisors[count++] = remaining;
    u32 h = allowed;
    u32 required = 1;
    while (count) {
        const u32 p = divisors[--count];
        while (h%p == 0 && powers.period(h/p)) h /= p;
        // Every p left in h is now required. Later tests remove only other primes.
        for (u32 temp = h; temp%p == 0; temp /= p) required *= p;
        if (required > cap) return 0;
    }
    assert(required == h && powers.period(h));
    return h;
}
} // namespace

int main() {
    const auto begin = std::clock();
    std::vector<u32> primes;
    auto strikes = sieve_strides(primes);
    std::vector<unsigned char> viable(block);
    std::vector<u32> allowed(block);
    u32 tested = 0, found = 0;
    for (u32 lo = start; lo < stop; lo += block) {
        const u32 hi = std::min(stop, lo+block);
        std::fill(viable.begin(), viable.end(), 1);
        for (auto& line : strikes) {
            u32 k = line.first;
            for (; k < hi; k += line.stride) viable[k-lo] = 0;
            line.first = k;
        }
        std::fill(allowed.begin(), allowed.end(), 1);
        for (u32 p : primes) {
            for (u32 power = p; power <= cap; power *= p) {
                const u32 first = (lo+power-1)/power*power;
                for (u32 k = first; k < hi; k += power) allowed[k-lo] *= p;
            }
        }
        for (u32 k = lo; k < hi; ++k) {
            if (!viable[k-lo]) continue;
            ++tested;
            const u32 h = joint_period(k, allowed[k-lo], primes);
            if (!h) continue;
            ++found;
            std::printf("%llu %u\n", static_cast<unsigned long long>(u64(step)*k+1), h);
        }
    }
    std::fprintf(stderr, "Prime divisors considered %u, small periods %u, CPU seconds %.3f\n",
                 tested, found, double(std::clock()-begin)/CLOCKS_PER_SEC);
}
