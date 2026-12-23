// Replay 13-row strips using all odd integers and all feasible endpoint pairs.
// c++ -std=c++17 -O3 prime_thirteen_ranks_strip_check.cpp -o /tmp/replay
// nice -n 19 /tmp/replay 38
#include "prime_thirteen_ranks_sieve.hpp"
#include <array>
#include <charconv>
#include <cstdint>
#include <cstdlib>
#include <utility>
#include <iostream>
#include <string_view>

constexpr int original = 14933623;
constexpr int all = (1 << 13) - 1;
using Line = std::array<int, 13>;

struct Fit {
    int error, first, slope, count;

    bool retains(int middle) const {
        return count == 1 && first + 6 * slope == middle;
    }
};

// Internally use zero-based indices throughout. The prime vector covers
// the entire grid, including any allowable movement beyond the strip.
template <bool by_value>
Fit fit(const std::vector<int>& primes, const Line& ranks) {
    auto distance = [&](int row, int index) {
        if constexpr (by_value) return std::abs(primes[index] - primes[ranks[row]]);
        return std::abs(index - ranks[row]);
    };
    // A feasible first guess gives upper bounds on the errors at both
    // endpoints. Test every pair of ranks in those bounds with an integer
    // positive step, counting ties directly.
    int trial = (ranks.back() - ranks.front()) / 12;
    assert(trial >= 1);
    Fit best{};
    for (int i = 0; i < 13; ++i)
        best.error = std::max(best.error, distance(i, ranks.front() + i * trial));

    auto bounds = [&](int row) {
        int lo = ranks[row], hi = lo;
        while (lo > 0 && distance(row, lo - 1) <= best.error) --lo;
        while (hi + 1 < int(primes.size()) && distance(row, hi + 1) <= best.error) ++hi;
        return std::pair{lo, hi};
    };
    auto [first_lo, first_hi] = bounds(0);
    auto [last_lo, last_hi] = bounds(12);
    for (int first = first_lo; first <= first_hi; ++first) {
        int initial = distance(0, first);
        if (initial > best.error) continue;
        int min_step = std::max(1, (last_lo - first + 11) / 12);
        int max_step = (last_hi - first) / 12;
        for (int b = min_step; b <= max_step; ++b) {
            int error = initial;
            for (int row : {12, 6, 3, 9, 1, 11, 4, 8, 2, 10, 5, 7}) {
                error = std::max(error, distance(row, first + row * b));
                if (error > best.error) break;
            }
            if (error < best.error || (error == best.error && !best.count))
                best = {error, first, b, 1};
            else if (error == best.error)
                ++best.count;
        }
    }
    assert(best.count > 0);
    return best;
}

struct Counts {
    int covered = 0, mixed_starts = 0, winning_starts = 0;
    int64_t mixed = 0, unique = 0, retained = 0, winners = 0;

    Counts operator+(const Counts& rhs) const {
        return {covered + rhs.covered, mixed_starts + rhs.mixed_starts,
                winning_starts + rhs.winning_starts, mixed + rhs.mixed,
                unique + rhs.unique, retained + rhs.retained, winners + rhs.winners};
    }

    void print(int d, const char* group) const {
        std::cout << "S " << d << ' ' << group << ' ' << covered << ' ' << mixed_starts
                  << ' ' << mixed << ' ' << unique << ' ' << retained << ' ' << winners
                  << ' ' << winning_starts << '\n';
    }
};

void check(const std::vector<int>& primes, int start, int d, Counts& group) {
    Line left{}, right{};
    int forced_right = 0, free_rows = 0;
    for (int i = 0; i < 13; ++i) {
        int value = start + i * step;
        auto lo = std::lower_bound(primes.begin(), primes.end(), value);
        auto hi = lo;
        while (hi != primes.end() && *hi < value + d) ++hi;
        bool a = lo != primes.end() && *lo == value;
        bool b = hi != primes.end() && *hi == value + d;
        if (!a && !b) return;
        left[i] = int(lo - primes.begin());
        right[i] = int(hi - primes.begin());
        if (!a) forced_right |= 1 << i;
        if (a && b) free_rows |= 1 << i;
    }
    auto before = group;
    // Enumerate each subset of rows having two primes, once.
    int subset = free_rows;
    do {
        int mask = forced_right | subset;
        subset = (subset - 1) & free_rows;
        if (mask == 0 || mask == all) continue;
        ++group.mixed;
        Line ranks{};
        for (int i = 0; i < 13; ++i)
            ranks[i] = mask & (1 << i) ? right[i] : left[i];
        Fit rank = fit<false>(primes, ranks);
        if (rank.count == 1) ++group.unique;
        if (!rank.retains(ranks[6])) continue;
        ++group.retained;
        Fit value = fit<true>(primes, ranks);
        if (!value.retains(ranks[6]) || value.slope == rank.slope) continue;
        ++group.winners;
        // Row one is bit zero in the decimal right mask. Report 1-based ranks.
        std::cout << "H " << d << ' ' << start << ' ' << mask << ' ' << rank.slope << ' '
                  << value.slope << ' ' << rank.first + 1 << ' ' << value.first + 1
                  << ' ' << rank.error << ' ' << value.error << '\n';
    } while (subset != free_rows);

    ++group.covered;
    group.mixed_starts += group.mixed > before.mixed;
    group.winning_starts += group.winners > before.winners;
}

int main(int argc, char** argv) {
    if (argc != 2) return 2;
    int maximum = 0;
    std::string_view input(argv[1]);
    const char* end = input.data() + input.size();
    auto parsed = std::from_chars(input.data(), end, maximum);
    if (parsed.ec != std::errc{} || parsed.ptr != end || maximum < 1 || maximum >= step)
        return 2;

    std::vector<int> primes;
    primes.reserve(28191098);
    // Bit j represents 2j+1. An extra word of zeros pads the last read.
    std::vector<uint64_t> bits(limit / 128 + 2);
    visit_in_order([&](int p) {
        primes.push_back(p);
        if (p != 2) bits[p / 128] |= uint64_t(1) << ((p / 2) % 64);
    });
    assert(primes.size() == 28191098);
    auto word = [&](int j) {
        int shift = j % 64;
        uint64_t low = bits[j / 64] >> shift;
        return shift ? low | (bits[j / 64 + 1] << (64 - shift)) : low;
    };

    // Check the sole possible source of pure, odd-column covers separately.
    std::vector<int> full;
    for (int j = 0; 2 * j + 1 + 12 * step <= limit; j += 64) {
        uint64_t mask = word(j);
        for (int row = 1; row < 13 && mask; ++row)
            mask &= word(j + row * (step / 2));
        while (mask) {
            full.push_back(2 * (j + __builtin_ctzll(mask)) + 1);
            mask &= mask - 1;
        }
    }
    assert(full.size() == 1 && full.front() == original);

    for (int d = 1; d <= maximum; ++d) {
        Counts saved, other;
        auto visit = [&](int n) {
            bool has_original = n == original || n + d == original;
            check(primes, n, d, has_original ? saved : other);
        };
        if (d % 2) {
            // To use both columns, the even column must supply 2 on row 1.
            visit(2);
            if (d == 1) visit(1);
            // Include both pure covers in the covered-start count only.
            visit(original);
            visit(original - d);
        } else {
            // Two even columns cannot supply row 2. For two odd columns
            // intersect 13 unions for 64 possible starting integers at once.
            int last = limit - 12 * step - d;
            for (int j = 0; 2 * j + 1 <= last; j += 64) {
                uint64_t mask = ~uint64_t(0);
                for (int row = 0; row < 13 && mask; ++row) {
                    int pos = j + row * (step / 2);
                    mask &= word(pos) | word(pos + d / 2);
                }
                while (mask) {
                    int n = 2 * (j + __builtin_ctzll(mask)) + 1;
                    if (n <= last) visit(n);
                    mask &= mask - 1;
                }
            }
        }
        (saved + other).print(d, "total");
        saved.print(d, "original");
        other.print(d, "other");
    }
}
