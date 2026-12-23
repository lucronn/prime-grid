// Read the viewer's packed wheel rows from stdin, then the 596 expanded windows.
// A column in a solution has >= 5 entries separated by multiples of 30,030.
// If one were divisible by a prime <= 13, at least four would be composite.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <vector>

namespace {
constexpr int limit = 536838145;
constexpr int wheel = 30030;
constexpr int height = (limit + wheel - 1) / wheel;
constexpr int units = 5760;
constexpr int blocks = units / 64;
using Word = std::uint64_t;
using Mask = std::array<Word, blocks>;
static_assert(sizeof(Mask) == units / 8);

const std::array<int, 5> left{0, 4, 7, 10, 12};
const std::array<int, 5> right{0, 8, 10, 11, 12};
const std::array<int, 5> inner_left{0, 2, 6, 7, 9};
const std::array<int, 7> inner_right{1, 2, 3, 6, 7, 8, 11};

struct Grid {
    std::vector<Mask> data;
    std::array<int, units> residues{};
    std::array<int, wheel> index{};

    Grid() : data(height) {
        int count = 0;
        index.fill(-1);
        for (int r = 1; r < wheel; ++r) {
            if (std::gcd(r, wheel) == 1) {
                index[r] = count;
                residues[count++] = r;
            }
        }
        assert(count == units);
        std::cin.read(reinterpret_cast<char*>(data.data()), height * sizeof(Mask));
        assert(std::cin);
        int good = 0;
        for (const auto& row : data)
            for (Word block : row) good += __builtin_popcountll(block);
        assert(good == 28191092);
    }

    bool contains(int n) const {
        if (n < 1 || n > limit) return false;
        int column = index[n % wheel];
        return column >= 0 && ((data[n / wheel][column / 64] >> (column % 64)) & 1);
    }

    // Enumerate all intercepts, even when the nominal row zero falls outside
    // the grid. Only the rows with a mark are constrained.
    template<std::size_t N>
    std::vector<int> intercepts(const std::array<int, N>& rows, int d) const {
        assert(d % wheel == 0);
        int first = -std::min(rows.front() * d, rows.back() * d) / wheel;
        int last = height - std::max(rows.front() * d, rows.back() * d) / wheel;
        std::vector<int> hits;
        for (int r = first; r < last; ++r) {
            Mask common = data[r + rows[0] * (d / wheel)];
            for (std::size_t i = 1; i < N; ++i) {
                const auto& next = data[r + rows[i] * (d / wheel)];
                for (int k = 0; k < blocks; ++k) common[k] &= next[k];
            }
            for (int k = 0; k < blocks; ++k) {
                Word block = common[k];
                while (block) {
                    int col = k * 64 + __builtin_ctzll(block);
                    hits.push_back(r * wheel + residues[col]);
                    block &= block - 1;
                }
            }
        }
        return hits;
    }
};

struct Frame {
    int a, d, h;

    bool distinct(bool full, int t = 0) const {
        std::array<int, 35> v{};
        int used = 0;
        for (int i = 0; i <= 12; ++i) v[used++] = a + i * d;
        for (int i : left) v[used++] = a + i * d - h;
        for (int i : right) v[used++] = a + i * d + h;
        if (full) {
            for (int i : inner_left) v[used++] = a + i * d + t;
            for (int i : inner_right) v[used++] = a + i * d + t + h;
        }
        auto end = v.begin() + used;
        std::sort(v.begin(), end);
        return std::adjacent_find(v.begin(), end) == end;
    }
};

void search(const Grid& grid, int d, const std::vector<int>& starts) {
    // Join ordered lists of the two five-mark columns at x + z = 2A.
    auto x = grid.intercepts(left, d);
    auto z = grid.intercepts(right, d);
    std::vector<Frame> frames;
    for (int a : starts) {
        auto j = z.rbegin();
        for (int value : x) {
            int need = 2 * a - value;
            while (j != z.rend() && *j > need) ++j;
            if (j == z.rend()) break;
            if (*j != need) continue;
            Frame frame{a, d, a - value};
            if (!frame.distinct(false)) continue;
            frames.push_back(frame);
            std::cout << "O " << a << ' ' << d << ' ' << frame.h << '\n';
        }
    }
    if (frames.empty()) return;
    auto candidates = grid.intercepts(inner_right, d);
    for (auto frame : frames) {
        for (int y : candidates) {
            int t = y - frame.h - frame.a;
            auto prime = [&](int i) { return grid.contains(frame.a + t + i * d); };
            if (!std::all_of(inner_left.begin(), inner_left.end(), prime)) continue;
            if (!frame.distinct(true, t)) continue;
            std::cout << "F " << frame.a << ' ' << d << ' ' << frame.h << ' ' << t << '\n';
        }
    }
}
}  // namespace

int main() {
    std::ios::sync_with_stdio(false);
    const Grid grid;
    std::map<int, std::vector<int>> starts;
    for (int i = 0; i < 596; ++i) {
        int a, d;
        std::cin >> a >> d;
        assert(std::cin && d > 0 && d % wheel == 0);
        for (int r = 0; r < 13; ++r) assert(grid.contains(a+r*d));
        starts[d].push_back(a);
        starts[-d].push_back(a+12*d);
    }
    for (const auto& [d, group] : starts) search(grid, d, group);
}
