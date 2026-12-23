// Independent sieve of J < q <= 2J. Solve N_j=0 using the Euclidean
// inverse of the progression step, with a positive power of 2.
#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <utility>
#include <vector>

using Entry = std::pair<uint32_t,uint32_t>;
constexpr uint32_t J = 1u << 27;
constexpr uint64_t A = 59604644775390625ULL;
constexpr uint32_t m = 332192752;

static uint32_t power2(uint32_t q) {
    uint64_t value = 1;
    for (uint32_t bit = 1u<<28; bit; bit >>= 1) {
        value = value*value % q;
        if (m & bit) value = (2*value) % q;
    }
    return uint32_t(value);
}

static uint32_t inverse(uint32_t n, uint32_t q) {
    int64_t a = q, b = n, u = 0, v = 1;
    while (b) {
        int64_t factor = a/b;
        a -= factor*b;
        u -= factor*v;
        std::swap(a,b);
        std::swap(u,v);
    }
    if (a != 1) throw std::runtime_error("nonunit progression step");
    return uint32_t((u%q+q)%q);
}

int main(int argc, char **argv) try {
    if (argc != 2) throw std::invalid_argument("expected path to the parent bitmap");
    std::ifstream file(argv[1], std::ios::binary);
    std::vector<uint8_t> kept(J/8);
    file.seekg(kept.size());
    if (!file.read(reinterpret_cast<char*>(kept.data()), kept.size()) || file.peek()!=EOF)
        throw std::runtime_error("invalid bitmap");
    // Index n/2 denotes the odd number n.
    std::vector<bool> composite(J);
    for (uint32_t p = 3; p*p < 2*J; p += 2) {
        if (composite[p/2]) continue;
        for (uint32_t k = p*p/2; k < J; k += p) composite[k] = true;
    }
    std::vector<Entry> factors;
    uint32_t primes = 0;
    for (uint32_t q = J+1; q < 2*J; q += 2) {
        if (composite[q/2]) continue;
        ++primes;
        uint64_t b = (A%q)*power2(q)%q;
        uint32_t j = (q-1-b)*inverse(uint32_t(6*b%q),q)%q;
        if ((1+b*(6*j+1))%q) throw std::runtime_error("invalid root");
        if (j < J && (kept[j/8]>>(j%8) & 1)) factors.emplace_back(j,q);
    }
    std::sort(factors.begin(),factors.end());
    for (auto [j,q] : factors) {
        const uint32_t record[] = {j,q};
        std::cout.write(reinterpret_cast<const char*>(record), sizeof(record));
    }
    if (!std::cout) throw std::runtime_error("failed to emit records");
    std::cerr << primes << "\n";
} catch (const std::exception &error) {
    std::cerr << error.what() << "\n";
    return 1;
}
