// Verify the a=1 family by capped division at simple roots modulo each prime.
// Process b in ascending order, keeping the first member of each signed class.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <ctime>
#include <iostream>
#include <vector>

using std::uint32_t;
using std::uint64_t;
constexpr uint32_t cutoff = 9'000'000;
constexpr uint32_t limit = 1u << 28;
constexpr uint32_t modulus = 1u << 25;
constexpr uint32_t block = 1u << 19;

static uint32_t power(uint64_t base, uint32_t exponent, uint32_t p) {
    uint64_t result = 1;
    while (exponent) {
        if (exponent & 1) result = result * base % p;
        base = base * base % p;
        exponent >>= 1;
    }
    return result;
}

// Tonelli–Shanks on (p-1)/3 = -1/3 mod p, a square for p = 1 mod 3.
static uint32_t root(uint32_t p) {
    const uint32_t value = (p-1)/3;
    uint32_t odd = p-1, order = 0;
    while (odd % 2 == 0) {
        odd /= 2;
        ++order;
    }
    uint64_t x = power(value, (odd+1)/2, p);
    uint64_t t = power(value, odd, p);
    if (t != 1) {
        uint32_t z = 2;
        while (power(z, (p-1)/2, p) != p-1) ++z;
        uint64_t c = power(z, odd, p);
        while (t != 1) {
            uint32_t i = 0;
            uint64_t y = t;
            while (y != 1) {
                y = y*y % p;
                ++i;
            }
            assert(i < order);
            const uint64_t adjust = power(c, 1u << (order-i-1), p);
            x = x*adjust % p;
            c = adjust*adjust % p;
            t = t*c % p;
            order = i;
        }
    }
    assert((3*x*x+1) % p == 0);
    return x;
}

struct Strike {
    uint32_t next;
    uint32_t prime;
    uint32_t cap;
};

static std::vector<Strike> make_strikes() {
    std::vector<Strike> strikes;
    std::vector<bool> composite(cutoff+1);
    for (uint32_t p = 3; p <= cutoff; p += 2) {
        if (composite[p]) continue;
        if (uint64_t(p)*p <= cutoff) {
            for (uint32_t j = p*p; j <= cutoff; j += 2*p) composite[j] = true;
        }
        if (p % 3 != 1) continue;
        uint32_t cap = p;
        while (cap <= cutoff/p) cap *= p;
        const uint32_t r = root(p);
        for (uint32_t b : {r, p-r}) {
            if (b % 2 == 0) b += p;
            strikes.push_back({(b-1)/2, p, cap});
        }
    }
    return strikes;
}

int main() {
    static_assert(limit % (4*block) == 0);
    auto strikes = make_strikes();
    assert(strikes.size() == 2*301'137);
    std::cout << "Split primes " << strikes.size()/2 << '\n';
    std::vector<uint64_t> remainder(block);
    std::vector<bool> seen(modulus/4);
    uint64_t count = 0, sum = 0, classes = 0, minima = 0;
    for (uint32_t start = 0; start < limit/2; start += block) {
        const uint32_t stop = start+block;
        for (uint32_t i = start; i < stop; ++i) {
            const uint64_t b = 2*i+1;
            remainder[i-start] = (3*b*b+1)/4;
        }
        for (auto& strike : strikes) {
            const uint32_t p = strike.prime;
            for (; strike.next < stop; strike.next += p) {
                auto& value = remainder[strike.next-start];
                value /= p;
                uint32_t removed = p;
                while (removed < strike.cap && value % p == 0) {
                    removed *= p;
                    value /= p;
                }
            }
        }
        for (uint32_t i = start; i < stop; ++i) {
            if (remainder[i-start] != 1) continue;
            const uint32_t b = 2*i+1;
            ++count;
            sum += b;
            const uint32_t x = b % modulus;
            const uint32_t key = std::min(x, modulus-x) >> 1;
            if (!seen[key]) {
                seen[key] = true;
                ++classes;
                minima += b;
            }
        }
        if (2*stop == limit/2) {
            assert(count == 11'806'538 && sum == 697'472'196'784'460);
            assert(classes == 6'628'979 && minima == 274'917'436'337'323);
        }
        if (2*stop == limit) {
            assert(count == 20'274'137 && sum == 2'387'422'303'533'341);
            assert(classes == 7'799'202 && minima == 494'601'600'479'800);
        }
        if (2*stop == limit/2 || 2*stop == limit) {
            std::cout << "b < " << 2*stop << " count " << count << " sum " << sum
                      << " signed classes " << classes << " sum of minima " << minima << '\n';
        }
    }
    std::cout << "CPU seconds " << double(std::clock())/CLOCKS_PER_SEC << '\n';
}
