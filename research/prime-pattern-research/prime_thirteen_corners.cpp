// Exact check for three corners of two paired rows after the congruence reduction.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>

using Int = __int128_t;
using Count = std::uint64_t;
constexpr int radix = 1 << 19;
constexpr int step = 30030;
constexpr int common = 7 * 11 * 13;
constexpr int size = 58;
using Counts = std::array<Count, 6>;

struct Totals {
    Counts vertical{};
    Counts corners{};
    Count pairs = 0;
};

std::array<int, size> labels;
std::vector<std::vector<Int>> by_sum(5 * 2070 + 1);

// Keep S = 1 + radix*A + radix^2*T. Only T requires 128 bits.
void generate(int start, int left, int sum, Int t) {
    if (left == 0) {
        assert(t > 0 && t < (Int(1) << 113));
        by_sum[sum].push_back(t);
        return;
    }
    for (int i = start; i <= size-left; ++i) {
        int k = labels[i];
        generate(i+1, left-1, sum+k, t * (1 + radix*k) + sum*k);
    }
}

void count_group(std::vector<Int>& values, Totals& counts) {
    std::sort(values.begin(), values.end());
    assert(std::adjacent_find(values.begin(), values.end()) == values.end());
    std::array<std::vector<Int>, common> prior;
    for (Int b : values) {
        auto& bucket = prior[b % common];
        for (Int a : bucket) {
            ++counts.pairs;
            Int delta = b - a;
            int remainder = int(delta % step);
            for (int j = 0; j < 6; ++j) {
                const int gap = 2*(j+1);
                if ((gap * remainder) % step) continue;
                ++counts.vertical[j];
                Int h = gap * delta / step;
                // Both endpoints of the vertical leg can be the corner,
                // and the horizontal leg can point either way.
                for (Int t : {a-h, a+h, b-h, b+h}) {
                    if (std::binary_search(values.begin(), values.end(), t))
                        ++counts.corners[j];
                }
            }
        }
        bucket.push_back(b);
    }
}

int main() {
    for (int& k : labels) {
        if (!(std::cin >> k) || k < 1545 || k > 2070) return 1;
    }
    for (int gap = 2; gap <= 12; gap += 2) {
        assert((step / std::gcd(gap, step)) % common == 0);
        for (int third : {50000-gap, 50000+gap, 50000+step-gap, 50000+step+gap}) {
            std::vector<Int> planted{50000, 50000+step, third};
            Totals test;
            count_group(planted, test);
            assert(test.corners[gap/2-1] == 1);
        }
    }
    generate(0, 5, 0, 0);
    Totals counts;
    Count products = 0;
    for (auto& group : by_sum) {
        products += group.size();
        if (group.size() >= 2) count_group(group, counts);
    }
    std::cout << "Products, same sum and residue pairs " << products << ' ' << counts.pairs << '\n';
    assert(products == 4582116);
    for (int i = 0; i < 6; ++i) {
        std::cout << "Gap, integral legs, corners " << 2*(i+1) << ' '
                  << counts.vertical[i] << ' ' << counts.corners[i] << '\n';
        assert(counts.corners[i] == 0);
    }
}
