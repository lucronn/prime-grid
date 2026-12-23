// c++ -O3 -std=c++17 prime_thirteen_equal_gaps_all.cpp -o /tmp/gaps_all
// nice -n 19 /tmp/gaps_all
#include "prime_thirteen_ranks_sieve.hpp"
#include <array>
#include <cstdint>
#include <iostream>

constexpr int side = 13;
constexpr int gap = 6;
constexpr int pair_width = side - gap;
constexpr int row_span = (side - 1) * step;
constexpr int history = side * step;

struct Counts {
    std::uint8_t primes, pairs;
};

struct Square {
    int primes, pairs, center;
};

bool prime_by_division(int n) {
    if (n < 2 || n % 2 == 0) return n == 2;
    for (int d = 3; d * d <= n; d += 2)
        if (n % d == 0) return false;
    return true;
}

void verify(Square square) {
    int primes = 0, pairs = 0;
    for (int i = 0; i < side; ++i) {
        std::array<bool, side> row{};
        for (int j = 0; j < side; ++j) {
            row[j] = prime_by_division(square.center + i * step + j - side / 2);
            primes += row[j];
        }
        for (int j = 0; j < pair_width; ++j) pairs += row[j] && row[j + gap];
    }
    assert(primes == square.primes && pairs == square.pairs);
}

int main() {
    std::vector<Counts> ring(history), columns(step);
    std::array<std::array<int, side * pair_width + 1>, side * side + 1> histogram{};
    std::vector<Square> records;
    int max_primes = 0, max_pairs = 0;
    int primes = 0, pairs = 0;

    // At n, column n mod step holds the counts at n, n-step, ..., n-12*step.
    // Store a pair at its right endpoint. The first six numbers see zero
    // padding in the initial ring, including the exceptional prime 2.
    auto advance = [&](int n, bool is_prime) {
        bool is_pair = is_prime && ring[(n + history - gap) % history].primes;
        auto& old = ring[n % history];
        auto& column = columns[n % step];
        column.primes += is_prime - old.primes;
        column.pairs += is_pair - old.pairs;
        old = {is_prime, is_pair};

        // A square ending at n uses 13 prime columns and the final seven
        // pair columns. Since step > 13, the departing columns are intact.
        primes += column.primes - columns[(n + step - side) % step].primes;
        pairs += column.pairs - columns[(n + step - pair_width) % step].pairs;
        if (n < row_span + side) return;
        ++histogram[primes][pairs];
        if (pairs >= 13 || primes >= 35) {
            std::cout << "T " << primes << ' ' << pairs << ' ' << n - row_span - side / 2 << '\n';
        }
        if (primes < max_primes && pairs < max_pairs) return;
        max_primes = std::max(max_primes, primes);
        max_pairs = std::max(max_pairs, pairs);
        records.push_back({primes, pairs, n - row_span - side / 2});
    };

    int next = 1;
    visit_in_order([&](int p) {
        while (next < p) advance(next++, false);
        advance(next++, true);
    });
    while (next <= limit) advance(next++, false);

    int total = 0;
    for (int p = 0; p <= max_primes; ++p) {
        for (int q = 0; q <= max_pairs; ++q) {
            int count = histogram[p][q];
            if (!count) continue;
            total += count;
            std::cout << "C " << p << ' ' << q << ' ' << count << '\n';
        }
    }
    assert(total == limit - row_span - side + 1);
    for (auto square : records) {
        if (square.primes != max_primes && square.pairs != max_pairs) continue;
        verify(square);
        std::cout << "M " << square.primes << ' ' << square.pairs << ' ' << square.center << '\n';
    }
}
