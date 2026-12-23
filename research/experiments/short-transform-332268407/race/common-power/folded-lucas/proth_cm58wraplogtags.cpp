// Keep at most six trial survivors per large prime dividing a shifted multiplier.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>

using u32 = std::uint32_t;
using u64 = std::uint64_t;
using Mask = std::vector<std::uint8_t>;

constexpr u32 length = 1u << 28;
constexpr u32 first = (1u << 17) + 2;
constexpr u32 last = first + 3*(length - 1);
constexpr u32 cutoff = 28'380;
constexpr u32 block = 1u << 18;
constexpr u64 modulus = (u64(1) << 61)-1;
static_assert(u64(cutoff + 1)*(cutoff + 1) > last);

static std::vector<u32> small_primes() {
    Mask composite(cutoff+1);
    std::vector<u32> primes;
    for (u32 p = 3; p <= cutoff; p += 2) {
        if (composite[p]) continue;
        primes.push_back(p);
        for (u32 v = p*p; v <= cutoff; v += 2*p) composite[v] = 1;
    }
    return primes;
}

static void select_tag(u32 p, const Mask& pool, std::vector<u64>& tags) {
    // first == 1 (mod 3), and p is its own inverse modulo 3.
    unsigned kept = 0;
    for (u32 w = p*(p%3); w <= last; w += 3*p) {
        if (w < first) continue;
        u32 i = (w-first)/3;
        if ((pool[i >> 3] >> (i & 7)) & 1) {
            tags.push_back((u64(p) << 32) | i);
            if (++kept == 6) break;
        }
    }
}

int main() try {
    Mask pool(length/8);
    if (!std::cin.read(reinterpret_cast<char*>(pool.data()), pool.size()))
        throw std::runtime_error("expected a packed 28-bit sieve");
    auto base = small_primes();
    std::vector<u64> tags;
    tags.reserve(10'000'000);
    Mask composite(block/2);
    for (u32 lo = cutoff+1; lo <= last; lo += block) {
        u32 hi = std::min(last+1, lo+block);
        std::fill(composite.begin(), composite.end(), 0);
        for (u32 p : base) {
            if (p*p >= hi) break;
            u32 start = std::max(p*p, ((lo+p-1)/p)*p);
            if (!(start & 1)) start += p;
            for (u32 v = start; v < hi; v += 2*p) composite[(v-lo)/2] = 1;
        }
        for (u32 p = lo; p < hi; p += 2) {
            if (!composite[(p-lo)/2]) select_tag(p, pool, tags);
        }
    }
    u64 product = 1;
    for (u64 row : tags) {
        u32 i = static_cast<u32>(row);
        auto label = 1 + (static_cast<unsigned __int128>(2+3*i) << 44);
        product = (product*(label%modulus)) % modulus;
    }
    std::cerr << product << '\n';
    std::cout.write(reinterpret_cast<const char*>(tags.data()), tags.size()*sizeof(u64));
    if (!std::cout) throw std::runtime_error("could not write tag list");
} catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
}
