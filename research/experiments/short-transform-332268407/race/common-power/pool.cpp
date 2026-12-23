/* Implicit Proth sequence N(j)=1+2^332192752 * 5^24 * (6j+1).
 * Write two bitmaps to stdout: common-exponent eligibility, then
 * eligibility plus the absence of prime divisors through count.
 */
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>

using Clock = std::chrono::steady_clock;
constexpr uint32_t exponent = 332192752;
constexpr uint64_t scale = 59604644775390625ULL;

struct Bits {
    std::vector<uint64_t> data;
    explicit Bits(uint32_t size) : data((size+63)/64) {}
    void mark(uint32_t i) { data[i/64] |= uint64_t(1) << (i%64); }
    bool test(uint32_t i) const { return data[i/64] >> (i%64) & 1; }
    void write() const {
        std::cout.write(reinterpret_cast<const char*>(data.data()), data.size()*8);
    }
};

static uint32_t power(uint64_t base, uint32_t n, uint32_t p) {
    uint64_t value = 1;
    while (n) {
        if (n & 1) value = value*base % p;
        base = base*base % p;
        n >>= 1;
    }
    return value;
}

// Convert u=6j+1 = residue (mod d) to the smallest j for d coprime to 6.
static void strike(Bits &bits, uint32_t count, uint32_t d, uint64_t residue) {
    while (residue%6 != 1) residue += d;
    for (uint64_t j = (residue-1)/6; j < count; j += d)
        bits.mark(j);
}

int main(int argc, char **argv) try {
    if (argc != 3) throw std::invalid_argument("expected count and LCM bound");
    const auto count = std::stoul(argv[1]);
    const auto limit = std::stoul(argv[2]);
    if (!count || count%64 || count > (1U<<27) || limit < 5 || limit > count)
        throw std::invalid_argument("parameters out of range");
    const uint32_t last = 6*count-5;
    auto start = Clock::now();
    Bits composite(last/2+1), ineligible(count), factor(count);
    for (uint32_t p = 3; uint64_t(p)*p <= last; p += 2)
        if (!composite.test(p/2))
            for (uint32_t j = p*p/2; j <= last/2; j += p) composite.mark(j);
    auto sieve_done = Clock::now();

    uint32_t primes = 2, trial = 3;
    for (uint32_t p = 5; p <= last; p += 2) {
        if (composite.test(p/2)) continue;
        ++primes;
        // A multiplier u divides lcm(1..limit) iff it contains no first
        // forbidden prime power. Powers of 2 and 3 never divide 6j+1.
        uint64_t forbidden = p;
        while (forbidden <= limit) forbidden *= p;
        if (forbidden <= last) strike(ineligible, count, forbidden, 0);
        if (p == 5 || p > count) continue;
        ++trial;
        const uint64_t coefficient = (scale%p)*power(2, exponent, p)%p;
        const uint32_t root = p-power(coefficient, p-2, p);
        if ((coefficient*root+1)%p) throw std::runtime_error("incorrect trial residue");
        strike(factor, count, p, root);
    }
    Bits eligible(count), kept(count);
    uint32_t all = 0, total = 0;
    uint64_t sum = 0;
    for (uint32_t j = 0; j < count; ++j) {
        if (ineligible.test(j)) continue;
        eligible.mark(j);
        ++all;
        if (factor.test(j)) continue;
        kept.mark(j);
        ++total;
        sum += 6*j+1;
    }
    auto end = Clock::now();
    eligible.write();
    kept.write();
    if (!std::cout) throw std::runtime_error("write failed");
    std::cerr << primes << " " << trial << " " << all << " " << total << " " << sum
              << " " << std::chrono::duration<double>(sieve_done-start).count()
              << " " << std::chrono::duration<double>(end-start).count() << std::endl;
    return 0;
} catch (const std::exception &error) {
    std::cerr << error.what() << std::endl;
    return 1;
}
