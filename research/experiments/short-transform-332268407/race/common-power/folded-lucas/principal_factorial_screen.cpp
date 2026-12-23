// Match the two mixed-radix halves for each trial prime. All input and output
// words use native byte order in the calling Python process.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <limits>
#include <string_view>
#include <vector>

using u32 = std::uint32_t;
using u64 = std::uint64_t;
using Index = std::uint16_t;

constexpr int low_count = 2160;
constexpr int high_count = 4096;
constexpr unsigned buckets = 1 << 15;
constexpr Index empty = std::numeric_limits<Index>::max();

struct Reducer {
    u32 q;
    u64 reciprocal;

    explicit Reducer(u32 prime) : q(prime), reciprocal(UINT64_MAX/prime) {}

    // For odd q, reciprocal=floor(2^64/q). The quotient is at most one low.
    u32 reduce(u64 value) const {
        const u64 quotient = (static_cast<unsigned __int128>(value)*reciprocal) >> 64;
        const u64 rest = value-quotient*q;
        return rest >= q ? rest-q : rest;
    }
};

struct Pair {
    u32 prime;
    u32 label;
};

static_assert(sizeof(Pair) == 2*sizeof(u32));

template<class T>
bool read_words(T& words) {
    return bool(std::cin.read(reinterpret_cast<char*>(words.data()),
                              words.size()*sizeof(words[0])));
}

static int match() {
    std::array<u64, low_count> low;
    std::array<u64, high_count> high;
    if (!read_words(low) || !read_words(high)) return 1;

    std::array<Index, buckets> heads;
    std::array<Index, low_count> next;
    std::array<u32, low_count> residues;
    std::vector<Pair> hits;
    std::array<u32, 2> row;
    while (read_words(row)) {
        const u32 q = row[0];
        const u32 multiplier = row[1];
        if (q <= (1u<<20) || q >= (1u<<21) || multiplier == 0 || multiplier >= q)
            return 2;
        const Reducer mod(q);
        heads.fill(empty);
        for (Index i = 0; i < low_count; ++i) {
            const auto value = mod.reduce(low[i]*multiplier);
            const auto bucket = value & (buckets-1);
            residues[i] = value;
            next[i] = heads[bucket];
            heads[bucket] = i;
        }

        // With H=high.back(), reversing the high list gives H/high[j].
        // The equation for a hit is -B*H*low[i] = H/high[j] mod q.
        for (u32 j = 0; j < high_count; ++j) {
            const auto value = mod.reduce(high[high_count-1-j]);
            for (Index i = heads[value & (buckets-1)]; i != empty; i = next[i]) {
                if (residues[i] == value) hits.push_back({q, j*low_count+i});
            }
        }
    }
    if (!std::cin.eof() || std::cin.gcount()) return 3;
    std::cout.write(reinterpret_cast<const char*>(hits.data()), hits.size()*sizeof(Pair));
    return std::cout ? 0 : 4;
}

// The independent count uses ordinary division throughout. Compute inverses
// modulo the prime q directly, without the reversed-list identity.
static u64 inverse(u64 value, u32 q) {
    u64 result = 1;
    for (u32 e = q-2; e; e >>= 1) {
        if (e & 1) result = result*value % q;
        value = value*value % q;
    }
    return result;
}

static int dense_count() {
    std::array<u64, 4320> low;
    std::array<u32, 11> high_primes;
    if (!read_words(low) || !read_words(high_primes)) return 1;

    // The top bits identify the current prime. The low 12 bits suffice for
    // the full multiplicity of any residue among the 2,048 high divisors.
    std::vector<u32> counts(1u<<21, 0);
    std::array<u64, 2048> targets;
    std::array<u32, 2> row;
    u32 stamp = 0;
    u64 total = 0;
    while (read_words(row)) {
        const u32 q = row[0];
        const u32 coefficient = row[1];
        if (q <= (1u<<20) || q >= counts.size() || !coefficient || coefficient >= q)
            return 2;
        stamp += 1u<<12;
        if (stamp == 0) return 3;
        targets[0] = q-inverse(coefficient, q);
        unsigned filled = 1;
        for (u32 prime : high_primes) {
            const u64 factor = inverse(prime, q);
            for (unsigned i = 0; i < filled; ++i)
                targets[filled+i] = targets[i]*factor % q;
            filled *= 2;
        }
        for (u64 target : targets)
            counts[target] = std::max(counts[target], stamp)+1;
        for (u64 value : low) {
            const u32 packed = counts[value % q];
            if (packed > stamp) total += packed-stamp;
        }
    }
    if (!std::cin.eof() || std::cin.gcount()) return 4;
    std::cout << total << '\n';
    return std::cout ? 0 : 5;
}

int main(int argc, char** argv) {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    if (argc == 1) return match();
    if (argc == 2 && std::string_view(argv[1]) == "count") return dense_count();
    return 6;
}
