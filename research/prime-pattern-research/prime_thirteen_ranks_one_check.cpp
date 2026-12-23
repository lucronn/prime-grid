// Independent unrestricted single-row check. Output ranks are one-based.
// c++ -O3 -std=c++17 prime_thirteen_ranks_one_check.cpp -o /tmp/prime_thirteen_ranks_one_check
// nice -n 19 /tmp/prime_thirteen_ranks_one_check
#include "prime_thirteen_ranks_sieve.hpp"
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>

constexpr int original = 14933623;
using Line = std::array<int, 13>;

bool is_original(int value) {
    return value >= original && value <= original + 12 * step && (value - original) % step == 0;
}

struct Fit {
    int first, slope, error;
    bool unique;

    bool keeps(int rank) const {
        return unique && first + 6 * slope == rank;
    }
};

// At slope b, first must belong to [high-e, low+e] and [1, last].
// The minimum real error times two is a convex maximum of affine functions.
struct Envelope {
    int low, high, last;

    int score() const {
        return std::max({high - low, 2 * (1 - low), 2 * (high - last)});
    }
};

Fit rank_fit(const Line& ranks, int count) {
    auto envelope = [&](int b) {
        int low = count, high = -count;
        for (int i = 0; i < 13; ++i) {
            if (!ranks[i]) continue; // Deleted center in the twelve-row test.
            int residual = ranks[i] - i * b;
            low = std::min(low, residual);
            high = std::max(high, residual);
        }
        return Envelope{low, high, count - 12 * b};
    };

    // Use the full slope domain even when the two targets at the ends
    // arrive in reverse order. Round the minimum only after the search.
    int lo = 1, hi = (count - 1) / 12;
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
    // An integer error admits an interval of slopes, so any tie at a
    // different slope also admits at least one immediate neighbor.
    bool unique = first == last &&
                  (slope == 1 || envelope(slope - 1).score() > 2 * error) &&
                  (slope == (count - 1) / 12 || envelope(slope + 1).score() > 2 * error);
    return {first, slope, error, unique};
}

// Convert a value bound to integer rank intervals. Intersect all pairwise
// slope constraints to make the thirteen intervals for first overlap.
Fit value_trial(const std::vector<int>& primes, const Line& ranks, int error) {
    const Fit impossible{0, 0, error, false};
    Line low, high;
    int lo = 1, hi = (int(primes.size()) - 2) / 12;
    for (int i = 0; i < 13; ++i) {
        int target = primes[ranks[i]];
        auto begin = primes.begin() + 1;
        auto end = primes.end();
        low[i] = int(std::lower_bound(begin, end, target - error) - primes.begin());
        high[i] = int(std::upper_bound(begin, end, target + error) - primes.begin()) - 1;
        for (int k = 0; k < i; ++k) {
            int gap = i - k;
            int upper = high[i] - low[k];
            if (upper < gap) return impossible;
            hi = std::min(hi, upper / gap);
            int lower = low[i] - high[k];
            if (lower > 0) lo = std::max(lo, (lower + gap - 1) / gap);
            if (lo > hi) return impossible;
        }
    }
    int first = low[0], last = high[0];
    for (int i = 1; i < 13; ++i) {
        first = std::max(first, low[i] - i * lo);
        last = std::min(last, high[i] - i * lo);
    }
    assert(first <= last);
    return {first, lo, error, lo == hi && first == last};
}

Fit value_fit(const std::vector<int>& primes, const Line& ranks, Fit rank) {
    int lo = -1, hi = 0;
    for (int i = 0; i < 13; ++i) {
        int fitted = primes[rank.first + i * rank.slope];
        hi = std::max(hi, std::abs(fitted - primes[ranks[i]]));
    }
    while (hi - lo > 1) {
        int error = (lo + hi) / 2;
        if (value_trial(primes, ranks, error).first) hi = error;
        else lo = error;
    }
    auto best = value_trial(primes, ranks, hi);
    assert(best.first);
    return best;
}

int fixed_error(const Line& ranks, int first, int slope) {
    int error = 0;
    for (int i = 0; i < 13; ++i) {
        if (ranks[i]) error = std::max(error, std::abs(ranks[i] - first - i * slope));
    }
    return error;
}

void check_start(const std::vector<int>& primes, int start) {
    int count = int(primes.size()) - 1;
    Line fixed{};
    int missing = -1;
    for (int i = 0; i < 13; ++i) {
        int target = start + i * step;
        auto it = std::lower_bound(primes.begin() + 1, primes.end(), target);
        if (it == primes.end() || *it != target) {
            assert(missing == -1);
            missing = i;
        } else {
            if (is_original(target)) return;
            fixed[i] = int(it - primes.begin());
        }
    }
    assert(missing >= 0);

    auto check = [&](int replacement, int slope) {
        int value = primes[replacement];
        if (is_original(value)) return;
        Line ranks = fixed;
        ranks[missing] = replacement;
        auto rank = rank_fit(ranks, count);
        if (!rank.keeps(ranks[6])) return;
        // A replacement may pass the necessary bounds at several slopes.
        if (slope && rank.slope != slope) return;
        std::cout << "R " << start << ' ' << value << ' ' << rank.slope << ' '
                  << rank.first << ' ' << rank.error << '\n';
        auto other = value_fit(primes, ranks, rank);
        if (!other.keeps(ranks[6]) || other.slope == rank.slope) return;
        std::cout << "W " << start << ' ' << value << ' ' << rank.slope << ' '
                  << other.slope << ' ' << rank.first << ' ' << other.first << ' '
                  << rank.error << ' ' << other.error << '\n';
    };

    if (missing == 6) {
        // At any radius T >= 6 a unique optimum hitting its center must
        // remain unique when the center is deleted. Otherwise at T there
        // is either an adjacent center on this slope, or an adjacent
        // feasible slope. In center coordinates every interval boundary
        // moves by at most six on a unit slope change, including grid
        // bounds. Either competitor therefore also satisfies the center.
        auto fit = rank_fit(fixed, count);
        if (fit.error >= 6) {
            if (fit.unique) check(fit.first + 6 * fit.slope, fit.slope);
        } else {
            // A full winner with T >= 6 would have the same twelve-row
            // optimum. For T <= 5, use the average of the fitted endpoints.
            int sum = fixed.front() + fixed.back();
            int lo = std::max(1, (sum - 10 + 1) / 2);
            int hi = std::min(count, (sum + 10) / 2);
            for (int y = lo; y <= hi; ++y) check(y, 0);
        }
        return;
    }

    int center = fixed[6];
    int max_slope = std::min(center - 1, count - center) / 6;
    for (int b = 1; b <= max_slope; ++b) {
        int first = center - 6 * b;
        int projected = first + missing * b;
        int error = fixed_error(fixed, first, b);
        // Pivot by one step about the free row, preserving its residual.
        // If either legal pivot fits all fixed rows at radius T, the
        // proposed solution cannot be the unique optimum at that radius.
        int cap = count - 1;
        if (b > 1) cap = fixed_error(fixed, first + missing, b - 1) - 1;
        if (first - missing >= 1 && first - missing + 12 * (b + 1) <= count) {
            cap = std::min(cap, fixed_error(fixed, first - missing, b + 1) - 1);
        }
        if (error > cap) continue;
        int lo = std::max(1, projected - cap);
        int hi = std::min(count, projected + cap);
        for (int y = lo; y <= hi; ++y) check(y, b);
    }
}

int main() {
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

    // Even starts contain at most one prime. Track zero and one missing
    // rows separately across 64 odd starts at a time.
    constexpr int last_start = limit - 12 * step;
    int starts = 0;
    for (int j = 0; 2 * j + 1 <= last_start; j += 64) {
        Word complete = ~Word(0), one_missing = 0;
        for (int i = 0; i < 13; ++i) {
            Word hit = word(j + i * (step / 2));
            one_missing = (one_missing & hit) | (complete & ~hit);
            complete &= hit;
        }
        while (one_missing) {
            int bit = __builtin_ctzll(one_missing);
            one_missing &= one_missing - 1;
            int start = 2 * (j + bit) + 1;
            if (start > last_start) continue;
            ++starts;
            check_start(primes, start);
        }
    }
    assert(starts == 53);
}
