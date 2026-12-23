// Independent replay of the crossing search with up to three moved rows.
// c++ -O3 -std=c++17 prime_thirteen_ranks_moves_check.cpp -o /tmp/check_moves
// nice -n 19 /tmp/check_moves
// nice -n 19 /tmp/check_moves four    # exactly three moves of 2 and one of 4, either sign
#include "prime_thirteen_ranks_sieve.hpp"
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <string_view>

constexpr int original = 14933623;
using Line = std::array<int, 13>;

struct Fit {
    int first, slope, error;
    bool unique;

    bool keeps(int rank) const {
        return unique && first + 6 * slope == rank;
    }
};

// At slope b the intercept must be in [high-e, low+e] and [1, last].
// Twice the smallest real error is a convex maximum of affine functions
// of b. Search it before rounding, since rounding can introduce ties.
struct Envelope {
    int low, high, last;

    int score() const {
        return std::max({high - low, 2 * (1 - low), 2 * (high - last)});
    }
};

Fit rank_fit(const Line& ranks, int count) {
    auto envelope = [&](int slope) {
        int low = ranks[0], high = ranks[0];
        for (int i = 1; i < 13; ++i) {
            int residual = ranks[i] - i * slope;
            low = std::min(low, residual);
            high = std::max(high, residual);
        }
        return Envelope{low, high, count - 12 * slope};
    };

    // The endpoint difference can change by at most twice a feasible error.
    int span = ranks.back() - ranks.front();
    assert(span >= 12);
    int bound = (envelope(span / 12).score() + 1) / 2;
    int lo = std::max(1, (span - 2 * bound + 11) / 12);
    int hi = std::min((count - 1) / 12, (span + 2 * bound) / 12);
    while (lo < hi) {
        int b = (lo + hi) / 2;
        if (envelope(b).score() <= envelope(b + 1).score()) hi = b;
        else lo = b + 1;
    }

    int slope = lo;
    auto range = envelope(slope);
    int error = (range.score() + 1) / 2;
    int first = std::max(1, range.high - error);
    int last = std::min(range.last, range.low + error);
    assert(first <= last);
    // Slopes attaining the integer optimum form one interval.
    bool unique = first == last &&
                  (slope == 1 || envelope(slope - 1).score() > 2 * error) &&
                  (slope == (count - 1) / 12 || envelope(slope + 1).score() > 2 * error);
    return {first, slope, error, unique};
}

// Direct endpoint enumeration for the second objective. The best rank
// progression supplies a feasible upper bound in ordinary integers.
Fit value_fit(const std::vector<int>& primes, const Line& ranks, Fit rank) {
    auto error_at = [&](int row, int index) {
        return std::abs(primes[index] - primes[ranks[row]]);
    };
    int bound = 0;
    for (int i = 0; i < 13; ++i)
        bound = std::max(bound, error_at(i, rank.first + i * rank.slope));
    auto lower = [&](int row) {
        int index = ranks[row];
        while (index > 1 && error_at(row, index - 1) <= bound) --index;
        return index;
    };
    auto upper = [&](int row) {
        int index = ranks[row];
        while (index + 1 < int(primes.size()) && error_at(row, index + 1) <= bound) ++index;
        return index;
    };
    int first_lo = lower(0), first_hi = upper(0);
    int last_lo = lower(12), last_hi = upper(12);
    Fit best{0, 0, bound + 1, false};
    for (int first = first_lo; first <= first_hi; ++first) {
        int start_error = error_at(0, first);
        if (start_error > best.error) continue;
        int min_slope = std::max(1, (last_lo - first + 11) / 12);
        int max_slope = (last_hi - first) / 12;
        for (int b = min_slope; b <= max_slope; ++b) {
            int error = start_error;
            for (int i : {12, 6, 3, 9, 1, 11, 4, 8, 2, 10, 5, 7}) {
                error = std::max(error, error_at(i, first + i * b));
                if (error > best.error) break;
            }
            if (error < best.error) best = {first, b, error, true};
            else if (error == best.error) best.unique = false;
        }
    }
    assert(best.first && best.error <= bound);
    return best;
}

struct Counts {
    std::int64_t starts = 0, choices = 0, unique = 0, retained = 0, winners = 0;
};

bool is_original(int value) {
    return value >= original && value <= original + 12 * step && (value - original) % step == 0;
}

void check_start(const std::vector<int>& primes, int start, Counts& group, bool four) {
    ++group.starts;
    const int radius = four ? 4 : 26;
    const int max_moves = four ? 4 : 3;
    std::array<std::vector<int>, 13> options;
    // A prime on an original row cannot be kept, but can still be replaced.
    std::array<int, 14> required{};
    for (int i = 12; i >= 0; --i) {
        int target = start + i * step;
        auto it = std::lower_bound(primes.begin() + 1, primes.end(), target - radius);
        bool can_stay = false;
        for (; it != primes.end() && *it <= target + radius; ++it) {
            if (is_original(*it)) continue;
            if (four && (*it - target) % 2 != 0) continue;
            options[i].push_back(int(it - primes.begin()));
            if (*it == target) can_stay = true;
        }
        required[i] = required[i + 1] + !can_stay;
        if (options[i].empty() || required[i] > max_moves) return;
    }

    Line ranks{};
    auto visit = [&](auto& self, int row, int remaining, bool used_four) -> void {
        if (row < 13) {
            int target = start + row * step;
            for (int index : options[row]) {
                int distance = std::abs(primes[index] - target);
                int cost = distance != 0;
                if (remaining - cost < required[row + 1]) continue;
                bool move_four = four && distance == 4;
                if (move_four && used_four) continue;
                ranks[row] = index;
                self(self, row + 1, remaining - cost, used_four || move_four);
            }
            return;
        }

        if (four && (remaining != 0 || !used_four)) return;
        ++group.choices;
        auto rank = rank_fit(ranks, int(primes.size()) - 1);
        if (rank.unique) ++group.unique;
        if (!rank.keeps(ranks[6])) return;
        ++group.retained;
        auto value = value_fit(primes, ranks, rank);
        if (!value.keeps(ranks[6]) || value.slope == rank.slope) return;
        ++group.winners;
        std::cout << "H " << start << ' ' << rank.slope << ' ' << value.slope << ' '
                  << rank.first << ' ' << value.first << ' ' << rank.error << ' ' << value.error;
        for (int i = 0; i < 13; ++i) std::cout << ' ' << primes[ranks[i]] - (start + i * step);
        std::cout << '\n';
    };
    visit(visit, 0, max_moves, false);
}

int main(int argc, char** argv) {
    bool four = argc == 2 && std::string_view(argv[1]) == "four";
    if (argc != 1 && !four) return 2;
    // Index zero is unused. Odd bit j represents 2j+1, including the start 1.
    std::vector<int> primes{0};
    primes.reserve(28191099);
    using Word = std::uint64_t;
    std::vector<Word> bits(limit / 128 + 2);
    visit_in_order([&](int p) {
        primes.push_back(p);
        if (p != 2) bits[p / 128] |= Word(1) << ((p / 2) % 64);
    });
    assert(primes.size() == 28191099);
    auto word = [&](int j) {
        int shift = j % 64;
        Word low = bits[j / 64] >> shift;
        return shift ? low | (bits[j / 64 + 1] << (64 - shift)) : low;
    };

    // Even columns contain at most the single prime 2. Count primes on 64
    // odd columns at once by adding the thirteen row masks with binary carries.
    std::array<Counts, 13> totals{};
    constexpr int last_start = limit - 12 * step;
    for (int j = 0; 2 * j + 1 <= last_start; j += 64) {
        Word ones = 0, twos = 0, fours = 0, eights = 0;
        for (int i = 0; i < 13; ++i) {
            Word hit = word(j + i * (step / 2));
            Word carry = ones & hit;
            ones ^= hit;
            Word next = twos & carry;
            twos ^= carry;
            eights ^= fours & next;
            fours ^= next;
        }
        Word mask = eights & (fours | twos | (four ? ones : 0));
        while (mask) {
            int bit = __builtin_ctzll(mask);
            mask &= mask - 1;
            int start = 2 * (j + bit) + 1;
            if (start > last_start) continue;
            int count = 8 + 4 * ((fours >> bit) & 1) + 2 * ((twos >> bit) & 1) + ((ones >> bit) & 1);
            assert((count == 13) == (start == original));
            if (start != original) check_start(primes, start, totals[count], four);
        }
    }
    for (int count = four ? 9 : 10; count <= 12; ++count) {
        const auto& g = totals[count];
        std::cout << "S " << count << ' ' << g.starts << ' ' << g.choices << ' '
                  << g.unique << ' ' << g.retained << ' ' << g.winners << '\n';
    }
}
