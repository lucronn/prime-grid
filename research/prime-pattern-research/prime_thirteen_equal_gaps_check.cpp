// Independent replay. Compile with c++ -std=c++17 -O3 and assertions enabled.
// Run in the research directory or pass the path to prime_thirteen.csv.
#include "prime_thirteen_ranks_sieve.hpp"
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <utility>

namespace {
using Word = std::uint64_t;
constexpr int last_bit = limit / 6;

// Each lane represents one residue modulo six. Its mirror lets a single
// word compare the primes at x+6k and x-6k for 64 consecutive k.
struct Lane {
    std::vector<Word> forward, backward;

    Lane() : forward(last_bit / 64 + 2), backward(last_bit / 64 + 2) {}

    void mark(int index) {
        int reverse = last_bit - index;
        forward[index / 64] |= Word(1) << (index % 64);
        backward[reverse / 64] |= Word(1) << (reverse % 64);
    }

    static Word read(const std::vector<Word>& bits, int index) {
        int block = index / 64;
        int shift = index % 64;
        Word low = bits[block] >> shift;
        return shift ? low | (bits[block + 1] << (64 - shift)) : low;
    }

    Word corners(int index, int k) const {
        return read(forward, index + k) & read(backward, last_bit - index + k);
    }
};

struct Primes {
    std::array<Lane, 2> lanes;

    Primes() {
        int count = 0;
        visit_in_order([&](int p) {
            ++count;
            if (p > 3) lanes[p % 6 == 5].mark(p / 6);
        });
        assert(count == 28191098);
    }

    bool contains(int x) const {
        if (x < 5 || x > limit) return x == 2 || x == 3;
        int residue = x % 6;
        if (residue != 1 && residue != 5) return false;
        const auto& bits = lanes[residue == 5].forward;
        return (bits[x / 384] >> ((x / 6) % 64)) & 1;
    }
};

// Reconstruct the five row lists directly from the original 169 integers.
struct Shape {
    std::vector<int> left, inner_left, inner_right, right;

    explicit Shape(const Primes& primes) {
        std::map<int, std::vector<int>> rows;
        for (int i = 0; i < 13; ++i)
            for (int x = -6; x <= 6; ++x)
                if (primes.contains(14933623 + i * step + x)) rows[x].push_back(i);
        left = rows.at(-6);
        inner_left = rows.at(-2);
        inner_right = rows.at(4);
        right = rows.at(6);
        assert(rows.size() == 5 && rows.at(0).size() == 13);
        assert(left.size() == 5 && right.size() == 5);
        assert(inner_left.size() == 5 && inner_right.size() == 7);
        assert(left.front() == 0 && left.back() == 12);
        assert(right.front() == 0 && right.back() == 12);
    }
};

using Window = std::pair<int, int>;

std::set<Window> read_windows(const char* path, const Primes& primes) {
    std::ifstream csv(path);
    std::string line;
    std::getline(csv, line);
    assert(line == "length,first,step,last" || line == "length,first,step,last\r");
    std::set<Window> windows;
    while (std::getline(csv, line)) {
        std::replace(line.begin(), line.end(), ',', ' ');
        std::istringstream fields(line);
        int length, first, d, last;
        fields >> length >> first >> d >> last;
        assert(fields && length >= 13 && d > 0 && d % step == 0);
        assert(first > 3 && first + (length - 1) * d == last && last <= limit);
        for (int i = 0; i < length; ++i) assert(primes.contains(first + i * d));
        for (int i = 0; i + 12 < length; ++i) {
            auto inserted = windows.emplace(first + i * d, d);
            assert(inserted.second);
        }
    }
    assert(csv.eof() && windows.size() == 596);
    return windows;
}

struct Outer {
    int a, d, h;

    bool distinct(const Shape& shape, const Primes& primes, bool full, int t = 0) const {
        std::array<int, 35> values;
        int count = 0;
        for (int i = 0; i < 13; ++i) values[count++] = a + i * d;
        auto add = [&](const std::vector<int>& rows, int offset) {
            for (int i : rows) values[count++] = a + i * d + offset;
        };
        add(shape.left, -h);
        add(shape.right, h);
        if (full) {
            add(shape.inner_left, t);
            add(shape.inner_right, t + h);
        }
        assert(count == (full ? 35 : 23));
        auto end = values.begin() + count;
        for (int i = 0; i < count; ++i) assert(primes.contains(values[i]));
        std::sort(values.begin(), end);
        return std::adjacent_find(values.begin(), end) == end;
    }
};

using ByStep = std::map<int, std::vector<Outer>>;

void find_outer(const Shape& shape, const Primes& primes, int first, int d, ByStep& hits) {
    // D is divisible by 6 and each column contains at least two distinct
    // primes. No column can contain 2 or 3. The simultaneous outer signs
    // therefore require 6 | h. Both row orientations use all four corners.
    int last = first + 12 * d;
    const auto& lane = primes.lanes[first % 6 == 5];
    int radius = std::min(first - 1, limit - last) / 6;
    for (int k = 1; k <= radius; k += 64) {
        Word mask = lane.corners(first / 6, k) & lane.corners(last / 6, k);
        while (mask) {
            int distance = 6 * (k + __builtin_ctzll(mask));
            mask &= mask - 1;
            assert(distance <= 6 * radius);
            for (int delta : {d, -d}) {
                int a = delta > 0 ? first : last;
                auto inside = [&](const std::vector<int>& rows, int offset) {
                    for (int j = 1; j <= 3; ++j)
                        if (!primes.contains(a + rows[j] * delta + offset)) return false;
                    return true;
                };
                for (int h : {distance, -distance}) {
                    if (!inside(shape.left, -h) || !inside(shape.right, h)) continue;
                    Outer outer{a, delta, h};
                    if (!outer.distinct(shape, primes, false)) continue;
                    hits[delta].push_back(outer);
                    std::cout << "O " << a << ' ' << delta << ' ' << h << '\n';
                }
            }
        }
    }
}

// Enumerate u = A+t+h once per signed D. The smallest marked number in
// this column is u+anchor*D. Its unmarked row-zero intercept u may be
// negative, and the column may use either prime residue modulo six.
std::vector<int> intercepts(const Primes& primes, const std::vector<int>& rows, int d) {
    int anchor = d > 0 ? rows.front() : rows.back();
    std::vector<int> shifts;
    for (int row : rows)
        if (row != anchor) shifts.push_back((row - anchor) * (d / 6));
    int end = last_bit - *std::max_element(shifts.begin(), shifts.end());
    std::vector<int> result;
    for (int residue : {1, 5}) {
        const auto& bits = primes.lanes[residue == 5].forward;
        for (int j = 0; j <= end; j += 64) {
            Word mask = bits[j / 64];
            for (int shift : shifts) {
                mask &= Lane::read(bits, j + shift);
                if (!mask) break;
            }
            while (mask) {
                int smallest = 6 * (j + __builtin_ctzll(mask)) + residue;
                result.push_back(smallest - anchor * d);
                mask &= mask - 1;
            }
        }
    }
    return result;
}

void complete(const Shape& shape, const Primes& primes, const ByStep& hits) {
    for (const auto& [d, group] : hits) {
        auto candidates = intercepts(primes, shape.inner_right, d);
        for (const Outer& outer : group) {
            for (int u : candidates) {
                auto matches = [&](int i) { return primes.contains(u - outer.h + i * outer.d); };
                if (!std::all_of(shape.inner_left.begin(), shape.inner_left.end(), matches))
                    continue;
                int t = u - outer.h - outer.a;
                if (!outer.distinct(shape, primes, true, t)) continue;
                std::cout << "F " << outer.a << ' ' << d << ' ' << outer.h << ' ' << t << '\n';
            }
        }
    }
}
}  // namespace

int main(int argc, char** argv) {
    if (argc > 2) return 2;
    const Primes primes;
    const Shape shape(primes);
    auto windows = read_windows(argc == 2 ? argv[1] : "prime_thirteen.csv", primes);
    ByStep hits;
    for (auto [first, d] : windows) find_outer(shape, primes, first, d, hits);
    complete(shape, primes, hits);
}
