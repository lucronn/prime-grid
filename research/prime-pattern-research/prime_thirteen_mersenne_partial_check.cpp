// Independent replay of the two learned-mask transfers on the coverage streams.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <vector>

#ifdef NDEBUG
#error Build with assertions enabled.
#endif

namespace {
constexpr int period = 27'720;
constexpr int million = 1'000'000;

int power_two(int exponent, int q) {
    int result = 1;
    for (int base = 2; exponent; exponent >>= 1) {
        if (exponent & 1) result = result * base % q;
        base = base * base % q;
    }
    return result;
}

std::array<int, period> make_masks() {
    std::array<int, period> masks;
    masks.fill(-1);
    for (int u = 1; u < period; u += 2)
        if (std::gcd(u, period) == 1) masks[u] = 4095;
    // All neighbors are odd. Bit zero is at -6D, bit six at +D.
    for (int q : {3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43}) {
        assert(power_two(period, q) == 1);
        for (int u = 1; u < period; u += 2) {
            if (masks[u] < 0) continue;
            const int n = power_two(u, q) - 1;
            for (int bit = 0; bit < 12; ++bit) {
                const int offset = bit < 6 ? bit - 6 : bit - 5;
                if ((n + 30'030 * offset) % q == 0) masks[u] &= ~(1 << bit);
            }
        }
    }
    return masks;
}

struct Count {
    int total = 0, passed = 0;
    void add(int k) {
        ++total;
        passed += k == 0;
    }
};

using Table = std::array<Count, 4096>;

// Counts from training supply the ranking. Outcomes stay in a separate table.
long double top_quarter(const Table& train, const Table& test, int quota_units) {
    std::vector<int> order;
    for (int i = 0; i < 4096; ++i)
        if (test[i].total) order.push_back(i);
    const auto better = [&](int i, int j) {
        return std::int64_t(train[i].passed + 1) * (train[j].total + 2)
             > std::int64_t(train[j].passed + 1) * (train[i].total + 2);
    };
    std::sort(order.begin(), order.end(), better);
    long double hits = 0;
    auto next = order.begin();
    while (quota_units > 0) {
        assert(next != order.end());
        const int first = *next;
        Count tie;
        do {
            const auto& bin = test[*next++];
            tie.total += bin.total;
            tie.passed += bin.passed;
        } while (next != order.end() && !better(first, *next));
        // Four quota units per full slot. Every member of a tie has equal weight.
        const int used = std::min(quota_units, 4 * tie.total);
        hits += static_cast<long double>(used) * tie.passed / (4 * tie.total);
        quota_units -= used;
    }
    return hits;
}

struct Group {
    Table masks{};
    Count pool;
    int direct = 0;
};

struct Transfer {
    int initial, cutoff;
    std::array<Table, 2> train{};
    std::array<Group, 2> test{};
    int training_rows = 0, groups = 0, evaluated = 0, passes = 0;
    long double learned = 0, direct = 0;

    void observe(int band, int residue, int mask, int k) {
        if (k && k <= initial) return;
        if (band < 390) {
            train[residue][mask].add(k);
            ++training_rows;
        } else if (band >= 391) {
            auto& group = test[residue];
            group.masks[mask].add(k);
            group.pool.add(k);
            group.direct += k == 0 || k > cutoff;
        }
    }

    void finish_band() {
        for (int r = 0; r < 2; ++r) {
            auto& group = test[r];
            const int n = group.pool.total, wins = group.pool.passed;
            assert(n > 0 && group.direct >= wins && 4 * group.direct >= n);
            learned += top_quarter(train[r], group.masks, n);
            // Every k=128 pass belongs to the direct screen's top tie.
            direct += static_cast<long double>(n) * wins / (4 * group.direct);
            evaluated += n;
            passes += wins;
            ++groups;
            group = {};
        }
    }

    void report() const {
        assert(groups == 2 * (450 - 391));
        std::cout << "Cuts " << initial << '/' << cutoff << " training " << training_rows
                  << " evaluation " << evaluated << " passes " << passes
                  << " slots " << evaluated / 4.0L << " uniform " << passes / 4.0L
                  << " learned " << learned << " direct " << direct << '\n';
    }
};
} // namespace

int main(int argc, char** argv) {
    if (argc != 3) return 2;
    std::ifstream records(argv[1], std::ios::binary), more(argv[2], std::ios::binary);
    if (!records || !more) return 1;
    const auto masks = make_masks();
    Transfer trials[] = {{16, 32}, {64, 96}};
    std::uint32_t previous = 0;
    int band = 0;
    for (int i = 0; i < 10'762'371; ++i) {
        unsigned char row[7];
        if (!records.read(reinterpret_cast<char*>(row), sizeof row)) return 1;
        const std::uint32_t p = row[0] | (row[1] << 8) | (row[2] << 16)
                              | (std::uint32_t(row[3]) << 24);
        assert(p > previous && p % 2 && row[4] <= 12 && row[5] <= 12 && row[6] <= 32);
        previous = p;
        if (i < 4'847'601) {
            assert(p >= 500'000 && p < 84 * million);
            continue;
        }
        assert(p >= 333 * million && p < 450 * million);
        const int k = more.get();
        assert(k >= 0 && k <= 128 && row[6] == (k <= 32 ? k : 0));
        const int current = p / million, mask = masks[p % period];
        assert(mask >= 0);
        if (current != band) {
            if (band >= 391)
                for (auto& trial : trials) trial.finish_band();
            band = current;
        }
        for (auto& trial : trials) trial.observe(band, (p % 4) / 2, mask, k);
    }
    assert(records.peek() == EOF && more.peek() == EOF && !records.bad() && !more.bad());
    std::cout << std::fixed << std::setprecision(10);
    for (auto& trial : trials) {
        trial.finish_band();
        trial.report();
    }
}
