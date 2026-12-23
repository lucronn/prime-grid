#pragma once

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <vector>

namespace gfn24_sieve {
using Index = std::uint32_t;
using Word = std::uint64_t;
using Bitmap = std::vector<Word>;

// The unique offset j in [0,p) for which 2^25*(first+j)+1 is divisible
// by the odd prime p. The seed is correct modulo 32. Three Newton steps
// give the inverse modulo 2^32 using unsigned wraparound.
inline Index offset(Index p, Index first) {
    Index t = (3u*p) ^ 2u;
    for (int i = 0; i < 3; ++i) t *= 2u - p*t;
    t &= (1u << 25) - 1;
    const Index root = Index((Word(p)*t - 1) >> 25);
    if (root >= first) return root - first;
    return p - 1 - (first - root - 1) % p;
}

// Return the first unprocessed index for the next cache block.
inline Index strike(Bitmap& bits, Index j, Index step, Index end) {
    for (; j < end; j += step) bits[j >> 6] &= ~(Word(1) << (j & 63));
    return j;
}

// Mark the five smallest odd primes once per repeating pattern.
// Taking 64 periods puts the next copy on a word boundary.
template<class FirstHit>
inline Bitmap candidates(Index count, FirstHit hit) {
    constexpr Index period = 3*5*7*11*13;
    const Index words = (count + 63) / 64;
    const Index pattern = std::min(words, period);
    Bitmap bits(words, ~Word(0));
    for (Index p : {3u, 5u, 7u, 11u, 13u})
        strike(bits, hit(p), p, 64*pattern);
    for (Index i = pattern; i < words; i += pattern)
        std::copy_n(bits.begin(), std::min(pattern, words-i), bits.begin()+i);
    if (count % 64) bits.back() &= (Word(1) << (count % 64)) - 1;
    return bits;
}

template<class Visit>
inline void visit(const Bitmap& bits, Visit emit) {
    for (Index i = 0; i < bits.size(); ++i) {
        Word word = bits[i];
        while (word) {
            emit(64*i + std::countr_zero(word));
            word &= word - 1;
        }
    }
}

inline Bitmap odd_primes(Index stop) {
    const Word last = (Word(stop-1) << 25) + 1;
    Index limit = Index(std::sqrt(double(last)));
    while (Word(limit)*limit > last) --limit;
    while (Word(limit+1)*(limit+1) <= last) ++limit;

    // Bit i denotes 2*i+1. The wheel also removes its five primes,
    // whose multiples were already struck in the progression bitmap.
    const Index count = (limit+1) / 2;
    Bitmap bits = candidates(count, [](Index p) { return p/2; });
    bits[0] &= ~Word(1);
    for (Index p = 17; p*p <= limit; p += 2) {
        const Index i = p/2;
        if ((bits[i >> 6] >> (i & 63)) & 1)
            strike(bits, p*p/2, p, count);
    }
    return bits;
}
} // namespace gfn24_sieve

// Enumerate exactly the k in [first,stop) for which q=2^25*k+1 is prime.
// Here 2^42 < q < 2^56, so every composite has a prime factor <2^28
// and no prime in the progression can strike itself. The odd-prime sieve
// needs at most 16 MiB, the progression bitmap at most 32 MiB.
inline std::vector<std::uint32_t> progression_primes(std::uint32_t first, std::uint32_t stop) {
    using namespace gfn24_sieve;
    if (first < (1u << 17) || first > stop || stop > (1u << 31) ||
        stop - first > (1u << 28))
        throw std::invalid_argument("invalid 2^25*k+1 sieve interval");
    if (first == stop) return {};

    const Index count = stop-first;
    Bitmap bits = candidates(count, [first](Index p) { return offset(p,first); });
    // A block of 2^18 indices occupies 32 KiB. Keep the frequent strikes
    // local to each block, and process sparse large primes in a single pass.
    struct Progression { Index step, next; };
    std::vector<Progression> small;
    visit(odd_primes(stop), [&](Index i) {
        const Index p = 2*i+1;
        const Index j = offset(p,first);
        if (j >= count) return;
        if (p < (1u << 16)) small.push_back({p,j});
        else strike(bits, j, p, count);
    });
    constexpr Index block = 1u << 18;
    for (Index begin = 0; begin < count; begin += block) {
        const Index end = std::min(begin+block, count);
        for (auto& row : small)
            row.next = strike(bits, row.next, row.step, end);
    }

    Index total = 0;
    for (Word word : bits) total += std::popcount(word);
    std::vector<Index> result;
    result.reserve(total);
    visit(bits, [&](Index i) { result.push_back(first+i); });
    return result;
}
