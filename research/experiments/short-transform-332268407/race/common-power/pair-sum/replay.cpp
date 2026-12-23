// Independent replay for the fixed full-size Proth family.
// Solve the congruence by positive exponents via Euler's theorem.
// Visit odd powers directly and exclude the next even power in each progression.
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>

using Big = unsigned __int128;
using Mask = std::vector<uint8_t>;
constexpr uint32_t count = 1u << 27;
constexpr uint32_t exponent = 332192808;

Big square(Big n, Big mod) {
    if (mod <= UINT64_MAX) return n*n % mod;
    Big value = 0;
    for (Big bits = n; bits; bits >>= 1) {
        if (bits & 1) value = (value+n)%mod;
        n = (n+n)%mod;
    }
    return value;
}

Big root(uint64_t p, Big mod) {
    const Big phi = mod - mod/p;
    const Big power = phi - (exponent+1)%phi;
    Big value = 1;
    Big bit = 1;
    while (2*bit <= power) bit *= 2;
    for (; bit; bit >>= 1) {
        value = square(value, mod);
        if (power & bit) {
            value += value;
            if (value >= mod) value -= mod;
        }
    }
    // j = -1/2 - 2^(-m-1) mod p^e.
    return ((mod-1)/2 + mod - value)%mod;
}

struct Test {
    uint32_t modulus;
    uint32_t multiplier = 1;
    Mask is_square;
    Test(uint32_t p) : modulus(p), is_square(p) {
        for (uint32_t x = 0; x < p; ++x) is_square[x*x%p] = 1;
        for (uint32_t j = 0; j < exponent%(p-1); ++j)
            multiplier = 2*multiplier%p;
    }
    bool excludes(uint64_t prime, uint32_t index) const {
        const uint32_t n = (1 + uint64_t(multiplier)*(2*index+1))%modulus;
        return !is_square[prime*n%modulus];
    }
};

bool exclude(uint64_t p, uint32_t j, const std::vector<Test>& tests) {
    if (p%8 != 1) return true;
    for (const Test& t : tests)
        if (t.excludes(p, j)) return true;
    return false;
}

int main() {
    std::vector<bool> composite(count/2);
    for (uint64_t p = 3; p*p < count; p += 2) {
        if (composite[p/2]) continue;
        for (uint64_t n = p*p; n < count; n += 2*p) composite[n/2] = true;
    }
    // Disjoint from the original test primes through 313.
    std::vector<Test> tests;
    for (unsigned p = 317; p < 1024; p += 2)
        if (!composite[p/2]) tests.emplace_back(p);
    Mask possible(count/8, 255), rough(count/8, 255);
    uint64_t primes = 0, certificates = 0;
    for (uint64_t p = 3; p < count; p += 2) {
        if (composite[p/2]) continue;
        ++primes;
        Big odd = p;
        while (true) {
            if (odd >= (Big(1) << 97)) throw std::overflow_error("power outside range");
            Big even = odd*p;
            Big next = root(p, even);
            Big first = next%odd;
            if (first >= count) break;
            uint32_t step = odd < count ? uint32_t(odd) : count;
            for (uint32_t j = uint32_t(first); j < count; j += step) {
                const uint8_t mask = 1u << (j%8);
                if (odd == p) rough[j/8] &= ~mask;
                if (!(possible[j/8]&mask)) continue;
                if (even >= count ? j == next : j%uint32_t(even) == next) continue;
                if (!exclude(p, j, tests)) throw std::runtime_error("no witness");
                possible[j/8] &= ~mask;
                ++certificates;
            }
            if (next >= count) break;
            if (even >= (Big(1) << 100)) throw std::overflow_error("next power outside range");
            odd = even*p;
        }
    }
    std::cerr << primes << ' ' << certificates << '\n';
    for (const Mask* mask : {&possible, &rough})
        std::cout.write(reinterpret_cast<const char*>(mask->data()), mask->size());
    return !std::cout;
}
