// Screen 1 + (2^h (2^s - 1) v)^4 for all v below 2^27 coprime to six.
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <ctime>
#include <vector>

using Word = std::uint32_t;
using Wide = std::uint64_t;
constexpr Word limit = 1u << 27;
constexpr Word s = 82589933;
constexpr Word h = 458270;

Wide power(Wide x, Word exponent, Word modulus) {
    Wide value = 1;
    while (exponent) {
        if (exponent & 1) value = value*x % modulus;
        x = x*x % modulus;
        exponent >>= 1;
    }
    return value;
}

void strike(std::vector<bool>& live, Word p) {
    const Wide multiplier = power(2, h, p)*(power(2, s, p) + p - 1) % p;
    assert(multiplier);
    // For p = 1 mod 8 every eighth root of exact order eight is a solution.
    Wide root = 0, step = 0;
    for (Word b = 2; b < p; ++b) {
        root = power(b, (p-1)/8, p);
        step = root*root % p;
        if (step*step % p == p-1) break;
    }
    assert(step*step % p == p-1);
    Wide residue = root*power(multiplier, p-2, p) % p;
    for (int j = 0; j < 4; ++j) {
        assert(power(residue*multiplier % p, 4, p) == p-1);
        // Convert v mod p to the index i of the odd number 2i+1.
        const Word start = (residue + ((residue & 1) ? 0 : p) - 1)/2;
        for (Word i = start; i < live.size(); i += p) live[i] = false;
        residue = residue*step % p;
    }
}

void report(const std::vector<bool>& live, Word cutoff, Word primes, double predicted) {
    Word first = 0, last = 0, count = 0;
    Wide sum = 0, digest = 14695981039346656037ull;
    for (Word i = 0; i < live.size(); ++i) {
        if (!live[i]) continue;
        const Word v = 2*i+1;
        if (!first) first = v;
        last = v;
        ++count;
        sum += v;
        digest = (digest ^ v)*1099511628211ull;
    }
    std::printf("%u %u %u %.2f %u %u %llu %016llx\n", cutoff, primes, count, predicted,
                first, last, static_cast<unsigned long long>(sum),
                static_cast<unsigned long long>(digest));
}

int main() {
    const auto begin = std::clock();
    // A composite 8j+1 has an odd divisor d at most its square root.
    std::vector<bool> trial(limit/8, true);
    for (Word d = 3; d*d < limit; d += 2) {
        // d*d is 1 mod 8, even when d is composite.
        for (Word j = (d*d-1)/8; j < trial.size(); j += d) trial[j] = false;
    }
    std::vector<bool> live(limit/2, true);
    for (Word i = 1; i < live.size(); i += 3) live[i] = false;
    double expected = (limit+1)/3;
    Word count = 0, j = 1;
    std::puts("cutoff eligible_primes survivors period_mean first last sum FNV64");
    for (Word cutoff : {65536u, 1u << 20, 1u << 24, limit}) {
        for (; j < cutoff/8; ++j) {
            if (!trial[j]) continue;
            const Word p = 8*j+1;
            strike(live, p);
            ++count;
            expected *= 1-4.0/p;
        }
        report(live, cutoff, count, expected);
    }
    std::printf("CPU seconds %.3f\n", double(std::clock()-begin)/CLOCKS_PER_SEC);
}
