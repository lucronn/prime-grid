// Exact double progressions at all step multiples, column by column.
#include "prime_thirteen_ranks_sieve.hpp"
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>

constexpr int rows = limit / step + 1;
static_assert(rows <= 65536);
using RowCounts = std::array<int, rows + 1>;
using Bits = std::array<std::uint64_t, (rows + 63) / 64 + 1>;
using Run = std::array<int, 5>;

int multiplier_bound(const RowCounts& below) {
    // A rank in row r lies in [below[r]+1, below[r+1]]. The two end
    // ranks must sum to the middle two. Reject only when impossible
    // over all starts, even if the four columns could vary separately.
    for (int m = (rows - 1) / 3; m > 0; --m) {
        for (int r = 0; r + 3*m < rows; ++r) {
            int ends_max = below[r+1] + below[r+3*m+1];
            int middle_min = below[r+m] + below[r+2*m] + 2;
            if (ends_max >= middle_min) return m;
        }
    }
    return 0;
}

// The last word is a zero sentinel, including for the final partial row.
inline std::uint64_t slice(const Bits& hits, int row) {
    int word = row / 64;
    int shift = row % 64;
    if (!shift) return hits[word];
    return (hits[word] >> shift) | (hits[word+1] << (64-shift));
}

void search(int x, int bound, const Bits& hits, const RowCounts& rank,
            std::vector<Run>& runs) {
    for (int m = 1; m <= bound; ++m) {
        for (int base = 0; base + 3*m < rows; base += 64) {
            auto starts = hits[base/64] & slice(hits, base+m)
                        & slice(hits, base+2*m) & slice(hits, base+3*m);
            while (starts) {
                int r = base + __builtin_ctzll(starts);
                starts &= starts - 1;
                int gap = rank[r+m] - rank[r];
                if (rank[r+2*m] != rank[r]+2*gap || rank[r+3*m] != rank[r]+3*gap)
                    continue;
                // Zero denotes a missing site, never a predecessor of rank gap.
                if (r >= m && rank[r-m] && rank[r-m] + gap == rank[r]) continue;
                int length = 4;
                while (r + length*m < rows && rank[r+length*m] == rank[r]+length*gap)
                    ++length;
                runs.push_back({r*step + x, m, length, rank[r], gap});
            }
        }
    }
}

int main() {
    std::vector<std::vector<std::uint16_t>> columns(step);
    for (int x = 0; x < step; ++x)
        if (std::gcd(x, step) == 1) columns[x].reserve(rows / 3);
    RowCounts below{};
    visit_in_order([&](int prime) {
        int row = prime / step;
        columns[prime % step].push_back(row);
        ++below[row+1];
    });
    std::partial_sum(below.begin(), below.end(), below.begin());
    int bound = multiplier_bound(below);
    std::cerr << "Multiplier upper bound " << bound << '\n';
    // Processing residues in increasing order visits each row's primes
    // in value order. Count even singleton columns (including 2 to 13).
    RowCounts next = below;
    std::vector<Run> runs;
    for (int x = 0; x < step; ++x) {
        if (columns[x].empty()) continue;
        RowCounts rank{};
        Bits hits{};
        for (int r : columns[x]) {
            rank[r] = ++next[r];
            hits[r/64] |= std::uint64_t(1) << (r%64);
        }
        if (columns[x].size() >= 4) search(x, bound, hits, rank, runs);
    }
    for (int r = 0; r < rows; ++r) assert(next[r] == below[r+1]);
    std::sort(runs.begin(), runs.end());
    for (auto [first, m, length, index, gap] : runs)
        std::cout << "Q " << first << ' ' << m << ' ' << length << ' ' << index
                  << ' ' << gap << '\n';
    std::cout << "N " << below.back() << '\n';
}
