// Check the 13 centers and five neighbors at every grid-compatible step.
// Count pairs of placements, not distinct unions of the required sites.
#include <array>
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <vector>

namespace {
// Even without coincidences a pair requires at most 36 distinct sites.
constexpr int primes[] = {2, 3, 5, 17, 19, 7, 11, 13, 23, 29, 31};
constexpr int prime_count = sizeof primes / sizeof primes[0];
constexpr int rows[] = {0, 6, 7, 8, 8};  // first row is zero
constexpr int columns[] = {-2, 4, 4, 4, 6};

struct Shape {
    std::uint64_t occupied[prime_count]{};
    bool admissible = true;

    Shape(int step, int vertical, int horizontal, int omitted) {
        for (int i = 0; i < prime_count; ++i) {
            const int p = primes[i];
            auto mark = [&](int offset) {
                const int residue = (offset % p + p) % p;
                occupied[i] |= std::uint64_t{1} << residue;
            };
            for (int y = -6; y <= 6; ++y) mark(y * step);
            for (int j = 0; j < 5; ++j) {
                if (j == omitted) continue;
                mark(vertical * (rows[j] - 6) * step + horizontal * columns[j]);
            }
            if (occupied[i] == (std::uint64_t{1} << p) - 1) admissible = false;
        }
    }
};

bool union_admissible(const Shape& left, const Shape& right, int distance, int limit = 31) {
    for (int i = 0; i < prime_count; ++i) {
        const int p = primes[i];
        if (p > limit) continue;
        const auto full = (std::uint64_t{1} << p) - 1;
        // Rotate the second copy by the distance between middle cells.
        // Two copies of a p-bit word fit because p <= 31.
        const auto twice = right.occupied[i] | (right.occupied[i] << p);
        const auto shifted = twice >> (p - distance % p);
        if (((left.occupied[i] | shifted) & full) == full) return false;
    }
    return true;
}

struct Counts {
    bool original, flip;
    int fixed = 0, any = 0;
};

Counts count(int step, int omitted) {
    const Shape shapes[] = {
        {step, 1, 1, omitted}, {step, 1, -1, omitted},
        {step, -1, 1, omitted}, {step, -1, -1, omitted}
    };
    assert(shapes[0].admissible == shapes[3].admissible);
    assert(shapes[1].admissible == shapes[2].admissible);
    Counts result{shapes[0].admissible, shapes[1].admissible};
    for (int a = 0; a < 4; ++a) {
        for (int b = 0; b < 4; ++b) {
            if (!shapes[a].admissible || !shapes[b].admissible) continue;
            // Frames intersect exactly for gaps u * step + x
            // and |u|, |x| <= 12. Order the two placements by center,
            // breaking ties by orientation and omitting identical pairs.
            for (int u = 0; u <= 12; ++u) {
                for (int x = -12; x <= 12; ++x) {
                    const int gap = u * step + x;
                    if (gap < 0 || (gap == 0 && a >= b)) continue;
                    if (!union_admissible(shapes[a], shapes[b], gap)) continue;
                    ++result.any;
                    if (a == 0 && b == 0) ++result.fixed;
                }
            }
        }
    }
    return result;
}
}  // namespace

bool is_prime(int n) {
    if (n < 2) return false;
    for (int d = 2; d <= n / d; ++d)
        if (n % d == 0) return false;
    return true;
}

// If both reflections pass, reverse around the same middle row. At most
// 22 distinct required sites, hence the tests through 19 suffice.
void check_reflections() {
    for (int m = 1; m <= 17 * 19; ++m) {
        const int s = 30030 * m;
        const Shape original(s, 1, 1, -1), mirror(s, 1, -1, -1);
        assert(original.admissible == (m % 17 != 16));
        assert(mirror.admissible == (m % 17 != 1));
        if (!original.admissible || !mirror.admissible) continue;
        const Shape vertical(s, -1, 1, -1);
        assert(union_admissible(original, vertical, 0));
    }
}

struct Placement {
    int a, b, u, v;
    std::array<std::array<bool, 31>, 4> allowed{};
    int area() const { return (13 - u) * (13 - std::abs(v)); }
};

// Only m=1 mod 17 remains. Fill a separate truth table for each
// surviving placement and count directly over the four other residues.
void check_period() {
    check_reflections();
    constexpr int divisors[] = {19, 23, 29, 31};
    std::array<std::vector<Placement>, 6> options;
    for (int omitted = 0; omitted <= 5; ++omitted) {
        auto shape = [omitted](int step, int i) {
            return Shape(step, i < 2 ? 1 : -1, i % 2 == 0 ? 1 : -1, omitted);
        };
        constexpr int s = 30030;
        for (int a = 0; a < 4; ++a) for (int b = 0; b < 4; ++b) {
            auto first = shape(s, a), second = shape(s, b);
            for (int u = 0; u <= 12; ++u) for (int v = -12; v <= 12; ++v) {
                const int gap = u * s + v;
                if (gap < 0 || (gap == 0 && a >= b)) continue;
                if (!union_admissible(first, second, gap, 17)) continue;
                Placement item{a, b, u, v};
                for (int j = 0; j < 4; ++j) {
                    const int p = divisors[j];
                    for (int m = 1; m <= p; ++m) {
                        const int step = s * m;
                        const auto left = shape(step, a), right = shape(step, b);
                        int i = 0;
                        while (primes[i] != p) ++i;
                        const int d = (u * step + v) % p;
                        auto occupied = left.occupied[i] | (right.occupied[i] << d);
                        occupied |= occupied >> p;
                        const auto all = (std::uint64_t{1} << p) - 1;
                        item.allowed[j][m % p] = (occupied & all) != all;
                    }
                }
                options[omitted].push_back(item);
            }
        }
    }
    std::array<std::map<int, int>, 6> counts;
    assert(options[5].size() == 2);
    for (int m = 0; m < 19 * 23 * 29 * 31; ++m) {
        for (int j = 5; j >= 0; --j) {
            int area = 0;
            for (const auto& item : options[j]) {
                const auto& p = item.allowed;
                if (p[0][m % 19] && p[1][m % 23] && p[2][m % 29] && p[3][m % 31])
                    area = std::max(area, item.area());
            }
            ++counts[j][area];
            if (j == 5 && area != 0) break;
            if (j < 5) assert(area > 0);
        }
    }
    for (int j = 0; j <= 5; ++j)
        for (auto [area, n] : counts[j])
            std::cerr << "Area " << j << ' ' << area << ' ' << n << '\n';
}

int main() {
    check_period();
    constexpr int last_step = (536838145 - 12) / 12;
    std::cout << "step,original,flip,fixed,any,dropA,dropB,dropC,dropD,dropE\n";
    for (int step = 30030; step <= last_step; step += 30030) {
        // An exceptional mark <=31 implies that the first center is <=37.
        for (int first = 2; first <= 37; ++first) {
            int i = 0;
            while (i < 13 && is_prime(first + i * step)) ++i;
            assert(i < 13);
        }
        const auto full = count(step, -1);
        std::array<int, 5> drops{};
        for (int j = 0; j < 5; ++j) {
            drops[j] = count(step, j).any;
            assert(drops[j] >= full.any);
        }
        if (step == 30030) {
            constexpr std::array<int, 5> saved = {12, 20, 8, 5, 8};
            assert(full.original && !full.flip && full.any == 0 && drops == saved);
        }
        std::cout << step << ',' << full.original << ',' << full.flip << ','
                  << full.fixed << ',' << full.any;
        for (int value : drops) std::cout << ',' << value;
        std::cout << '\n';
    }
}
