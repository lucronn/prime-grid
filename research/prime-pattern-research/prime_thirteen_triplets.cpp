// Each bit represents one pair of numbers separated by 120116.
#include "prime_thirteen_ranks_sieve.hpp"
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <string>

namespace {
using Wide = std::int64_t;
using Word = std::uint64_t;
constexpr int gap = 4*step-4;
constexpr int segment = 1 << 18;
using Block = std::array<Word, segment/64+1>;
using Starts = std::array<unsigned char, 1 << 15>;

struct Prime {
    int p;
    int inverse;
};

std::vector<Prime> factors(Wide upper) {
    int limit = 1;
    while (Wide(limit+1)*(limit+1) <= upper) ++limit;
    std::vector<bool> composite(limit+1);
    std::vector<Prime> primes;
    for (int p = 2; p <= limit; ++p) {
        if (composite[p]) continue;
        if (Wide(p)*p <= limit)
            for (int n = p*p; n <= limit; n += p) composite[n] = true;
        if (step%p == 0) continue;
        Wide inv = p-1, power = step%p;
        for (int k = p-2; k; k >>= 1) {
            if (k&1) inv = inv*power%p;
            power = power*power%p;
        }
        assert((inv*step+1)%p == 0);
        primes.push_back({p, int(inv)});
    }
    return primes;
}

Starts make_lookup() {
    Starts lookup{};
    // Eight consecutive windows of eight pairs span fifteen positions.
    for (int bits = 0; bits < int(lookup.size()); ++bits)
        for (int j = 0; j < 8; ++j)
            if (__builtin_popcount((bits >> j)&255) >= 6)
                lookup[bits] |= 1 << j;
    return lookup;
}

void report(const Starts& lookup, const Block& rows, Wide first, int count) {
    for (int i = 0; i < count; i += 64) {
        Word bits = rows[i/64];
        const Word next = rows[i/64+1];
        for (int offset = 0; offset < 64; offset += 8) {
            int window = bits & 32767;
            if (offset == 56) window |= (next & 127) << 8;
            for (int starts = lookup[window]; starts; starts &= starts-1) {
                int j = __builtin_ctz(starts);
                if (i+offset+j >= count) break;
                std::cout << first+Wide(i+offset+j)*step << ' '
                          << ((window >> j)&255) << '\n';
            }
            bits >>= 8;
        }
    }
}

void scan(Wide low, Wide high) {
    const Starts lookup = make_lookup();
    const auto primes = factors(high+7*step+gap);
    Block rows;
    int columns = 0;
    for (int r = 1; r < step; ++r) {
        // If a wheel prime divides either column, at most one pair can survive.
        if (std::gcd(r,step) != 1 || std::gcd(r+gap,step) != 1) continue;
        ++columns;
        Wide initial = low + (r+step-low%step)%step;
        for (Wide first = initial; first <= high; first += Wide(segment)*step) {
            int count = std::min<Wide>(segment, (high-first)/step+1);
            rows.fill(~Word(0));
            if (first == 1) rows[0] &= ~Word(1);
            Wide last = first+Wide(count+6)*step+gap;
            for (auto [p, inverse] : primes) {
                if (Wide(p)*p > last) break;
                for (Wide base : {first, first+gap}) {
                    int j = (base%p)*inverse%p;
                    if (base+Wide(j)*step == p) j += p;
                    for (; j < count+7; j += p)
                        rows[j/64] &= ~(Word(1) << (j%64));
                }
            }
            report(lookup, rows, first, count);
        }
    }
    assert(columns == 1485);
}
} // namespace

int main(int argc, char** argv) {
    assert(argc == 3);
    Wide low = std::stoll(argv[1]), high = std::stoll(argv[2]);
    assert(low >= 1 && low <= high && high <= (Wide(1)<<42));
    scan(low, high);
}
