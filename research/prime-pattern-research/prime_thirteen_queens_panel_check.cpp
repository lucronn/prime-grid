// Independent 13-prime panel check. Build with -std=c++17 -O3 and assertions.
// Read the maximal progressions from prime_thirteen.csv on standard input.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <iterator>
#include <map>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#ifdef NDEBUG
#error Enable assertions to check primality and counting invariants.
#endif

using Six = std::array<int, 6>;
using Wide = std::int64_t;

// Deterministic strong probable-prime bases 2, 7 and 61 suffice below 2^32.
// All products here are < (537,000,000)^2 and fit in signed 64 bits.
bool prime(int n) {
    if (n < 2) return false;
    assert(n < 537000000);
    for (int p : {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61})
        if (n % p == 0) return n == p;
    int odd = n-1;
    while (odd % 2 == 0) odd /= 2;
    for (Wide base : {2, 7, 61}) {
        Wide x = 1;
        for (int e = odd; e; e >>= 1) {
            if (e & 1) x = x*base % n;
            base = base*base % n;
        }
        if (x == 1) continue;
        for (int e = odd; e < (n-1)/2 && x != n-1; e *= 2)
            x = x*x % n;
        if (x != n-1) return false;
    }
    return true;
}

bool trial(int n) {
    if (n < 2) return false;
    for (int d = 2; d*d <= n; ++d)
        if (n % d == 0) return false;
    return true;
}

struct Placement {
    int pairs = 0;
    bool linear = false;
};

// Put both halves explicitly onto the 13 x 13 torus.  Record the row
// sequence in order of increasing |column|.  Requiring a positive column
// at row 1 selects exactly one of the two globally reflected placements.
std::map<Six, Placement> placements() {
    std::map<Six, Placement> result;
    Six order{1, 2, 3, 4, 5, 6};
    do {
        for (int mask = 0; mask < 32; ++mask) {
            bool valid = true, linear = true;
            int covered = 1, rising = 1, falling = 1;
            for (int i = 1; i <= 6; ++i) {
                bool flipped = i > 1 && (mask & (1 << (i-2)));
                int y = flipped ? -order[i-1] : order[i-1];
                if ((y-order[0]*i) % 13) linear = false;
                for (int sign : {1, -1}) {
                    int x = sign*i, col = sign*y;
                    int a = 1 << ((13+x+col) % 13);
                    int b = 1 << ((13+x-col) % 13);
                    int c = 1 << ((13+col) % 13);
                    if ((rising & a) || (falling & b) || (covered & c)) valid = false;
                    covered |= c;
                    rising |= a;
                    falling |= b;
                }
            }
            if (!valid) continue;
            assert(rising == 8191 && falling == 8191 && covered == 8191);
            Six rows{};
            for (int j = 0; j < 6; ++j) rows[order[j]-1] = j;
            auto& record = result[rows];
            ++record.pairs;
            if (linear) {
                assert(order[0] >= 2 && !record.linear);
                record.linear = true;
            }
        }
    } while (std::next_permutation(order.begin(), order.end()));
    return result;
}

struct Totals {
    Wide selections = 0, pairs = 0, linear = 0;
    void add(Placement value) {
        ++selections;
        pairs += value.pairs;
        linear += value.linear;
    }
};

void examine(int first, int step, const std::map<Six, Placement>& patterns) {
    int center = first + 6*step;
    std::array<std::vector<int>, 6> candidates;
    assert(trial(center));
    for (int i = 1; i <= 6; ++i) {
        int a = center-i*step, b = center+i*step;
        assert(trial(a) && trial(b));
        for (int h = 1; h <= 15014; ++h) {
            // Keep h unrestricted here in case a-h is a small prime.
            if (a-h <= 61) assert(prime(a-h) == trial(a-h));
            if (!prime(a-h) || !prime(a+h) || !prime(b-h) || !prime(b+h)) continue;
            for (int n : {a-h, a+h, b-h, b+h}) assert(trial(n));
            candidates[i-1].push_back(h);
        }
    }
    Totals all, corner;
    int radius = 0;
    // Exhaustively visit each increasing tuple for a viable rank order.
    // Its order determines how many signed pairs this one tuple contributes.
    for (const auto& [rows, placement] : patterns) {
        const auto& order = rows;
        const auto& record = placement;
        auto visit = [&](auto&& self, int level, int last, bool h6) -> void {
            if (level == 6) {
                all.add(record);
                if (h6) corner.add(record);
                if (!radius || last < radius) radius = last;
                return;
            }
            int row = order[level];
            for (int h : candidates[row])
                if (h > last) self(self, level+1, h, h6 || (row == 5 && h == 6));
        };
        visit(visit, 0, 0, false);
    }
    assert(corner.selections <= all.selections && all.selections <= all.pairs);
    assert(all.linear <= all.selections && (all.selections == 0) == (radius == 0));
    std::cout << first << ' ' << step << ' ' << all.selections << ' ' << all.pairs << ' '
              << all.linear << ' ' << corner.selections << ' ' << corner.pairs << ' '
              << corner.linear << ' ' << radius << '\n';
}

// A path is represented by the rows carrying columns +1,-1,+2,-2,...,+6,-6.
// The central cell has row 6 and column zero.  Represent rows by CSV indices.
using Path = std::array<int, 12>;

std::vector<Path> mirror_paths() {
    std::vector<Path> result;
    Path rows{};
    auto place = [&](auto&& self, int k, int occupied, int rising, int falling) -> void {
        if (k == 12) {
            assert(occupied == 8191 && rising == 8191 && falling == 8191);
            result.push_back(rows);
            return;
        }
        int col = (k/2+1) * (k%2 == 0 ? 1 : -1);
        // Retain the reflection in which the +1 cell is above the -1 cell.
        for (int r = k == 1 ? rows[0]+1 : 0; r < 13; ++r) {
            int a = 1 << r;
            int b = 1 << ((13+r+col) % 13);
            int c = 1 << ((13+r-col) % 13);
            if ((a & occupied) || (b & rising) || (c & falling)) continue;
            rows[k] = r;
            self(self, k+1, occupied | a, rising | b, falling | c);
        }
    };
    place(place, 0, 1 << 6, 1 << 6, 1 << 6);
    assert(result.size() == 174);
    return result;
}

using Values = std::array<Wide, 13>;
using Exact = __int128;

Exact power_sum(const Values& values, int degree) {
    assert(2 <= degree && degree <= 4);
    Exact total = 0;
    for (Wide n : values) {
        Exact power = n;
        for (int j = 1; j < degree; ++j) power *= n;
        total += power;
    }
    return total;
}

bool same_fifth(const Values& a, const Values& b) {
    // The product of these pairwise coprime moduli exceeds 2^179.
    // Each nonnegative fifth sum is below 13 * (2^30)^5 < 2^154.
    constexpr Wide base = Wide(1) << 60;
    for (Wide m : {base-1, base, base+1}) {
        auto fifth = [m](Wide n) {
            Exact square = n*n;
            return (square*square % m)*n;
        };
        Exact sum = 0;
        for (int r = 0; r < 13; ++r) sum += fifth(a[r])-fifth(b[r]);
        if (sum % m) return false;
    }
    return true;
}

struct Moments {
    Wide pairs = 0, eq2 = 0, eq3 = 0, eq4 = 0, eq5 = 0, ref2 = 0, ref3 = 0;
};

struct Recovery {
    Wide cases = 0, squares = 0, both = 0, unique_squares = 0, unique_both = 0;

    void count(const Values& left, const Values& right) {
        // Keep the first left prime fixed to remove the swap of the groups.
        // Any other balanced partition exchanges equally many entries.
        // Neither side may use the shared central prime.
        using Signature = std::pair<Wide, Wide>;
        std::array<std::vector<Signature>, 12> by_size;
        auto subsets = [](const Values& path, int begin, auto emit) {
            auto visit = [&](auto&& self, int r, int size, Wide squares, Wide sum) -> void {
                if (r == 13) {
                    if (size < 12) emit(size, squares, sum);
                    return;
                }
                self(self, r+1, size, squares, sum);
                if (r != 6)
                    self(self, r+1, size+1, squares+path[r]*path[r], sum+path[r]);
            };
            visit(visit, begin, 0, 0, 0);
        };
        subsets(left, 1, [&](int k, Wide q, Wide s) { by_size[k].emplace_back(q, s); });
        for (auto& bucket : by_size) std::sort(bucket.begin(), bucket.end());
        Wide square_count = 0, both_count = 0;
        subsets(right, 0, [&](int k, Wide q, Wide s) {
            const auto& bucket = by_size[k];
            auto it = std::lower_bound(bucket.begin(), bucket.end(), Signature{q, 0});
            while (it != bucket.end() && it->first == q) {
                ++square_count;
                if (it->second == s) ++both_count;
                ++it;
            }
        });
        assert(square_count >= both_count && both_count >= 1);
        ++cases;
        squares += square_count;
        both += both_count;
        unique_squares += square_count == 1;
        unique_both += both_count == 1;
    }
};

void check_moments(int first, int step, const std::vector<Path>& paths, Recovery& recovery) {
    Values line{};
    std::array<std::vector<int>, 13> offsets;
    for (int r = 0; r < 13; ++r) {
        int n = first+r*step;
        line[r] = n;
        assert(trial(n));
        if (r == 6) continue;
        for (int h = 1; h <= 15014; ++h) {
            if (n-h <= 61) assert(prime(n-h) == trial(n-h));
            if (prime(n-h) && prime(n+h)) offsets[r].push_back(h);
        }
    }
    std::array<std::array<std::vector<int>, 13>, 13> common;
    for (int a = 0; a < 13; ++a)
        for (int b = a+1; b < 13; ++b) {
            auto& both = common[a][b];
            std::set_intersection(offsets[a].begin(), offsets[a].end(),
                                  offsets[b].begin(), offsets[b].end(), std::back_inserter(both));
            for (int h : both)
                for (int r : {a, b})
                    assert(trial(int(line[r])-h) && trial(int(line[r])+h));
            common[b][a] = both;
        }

    const Exact target2 = power_sum(line, 2), target3 = power_sum(line, 3);
    Values left = line, right = line;
    Moments stats;
    for (const auto& rows : paths) {
        auto visit = [&](auto&& self, int index, int last) -> void {
            if (index == 12) {
                // Every row occurs once. Each path uses both signs of each h,
                // so its first power sum automatically agrees with the line.
                ++stats.pairs;
                Exact a = power_sum(left, 2), b = power_sum(right, 2);
                if (a == target2) {
                    ++stats.ref2;
                    if (power_sum(left, 3) == target3) ++stats.ref3;
                }
                if (b == target2) {
                    ++stats.ref2;
                    if (power_sum(right, 3) == target3) ++stats.ref3;
                }
                if (a != b) return;
                ++stats.eq2;
                recovery.count(left, right);
                if (power_sum(left, 3) != power_sum(right, 3)) return;
                ++stats.eq3;
                if (power_sum(left, 4) != power_sum(right, 4)) return;
                ++stats.eq4;
                if (same_fifth(left, right)) ++stats.eq5;
                return;
            }
            int a = rows[index], b = rows[index+1];
            for (int h : common[a][b]) {
                if (h <= last) continue;
                left[a] = line[a]+h;
                left[b] = line[b]-h;
                right[a] = line[a]-h;
                right[b] = line[b]+h;
                self(self, index+2, h);
            }
        };
        visit(visit, 0, 0);
    }
    std::cout << first << ' ' << step << ' ' << stats.pairs << ' ' << stats.eq2
              << ' ' << stats.eq3 << ' ' << stats.eq4 << ' ' << stats.eq5
              << ' ' << stats.ref2 << ' ' << stats.ref3 << '\n';
}

int main(int argc, char** argv) {
    bool moments = argc == 2 && std::string(argv[1]) == "--moments";
    if (argc != 1 && !moments) return 1;
    const auto paths = moments ? mirror_paths() : std::vector<Path>{};
    const auto patterns = placements();
    int pairs = 0, linear = 0;
    for (const auto& entry : patterns) {
        pairs += entry.second.pairs;
        linear += entry.second.linear;
    }
    assert(linear == 5);
    std::cerr << "Rank orders, signed pairs, linear orders: " << patterns.size()
              << ' ' << pairs << ' ' << linear << '\n';
    std::string line;
    std::getline(std::cin, line);
    int windows = 0;
    Recovery recovery;
    while (std::getline(std::cin, line)) {
        std::replace(line.begin(), line.end(), ',', ' ');
        std::istringstream parse(line);
        int length, first, step, last;
        if (!(parse >> length >> first >> step >> last)) return 1;
        assert(length >= 13 && step % 30030 == 0 && first > 0 && last <= 536838145);
        assert(first + (length-1)*step == last);
        for (int start = 0; start+13 <= length; ++start) {
            if (moments) check_moments(first+start*step, step, paths, recovery);
            else examine(first+start*step, step, patterns);
            ++windows;
        }
    }
    assert(windows == 596);
    if (moments)
        std::cerr << "Cases, square partitions, joint partitions, unique square, unique joint: "
                  << recovery.cases << ' ' << recovery.squares << ' ' << recovery.both
                  << ' ' << recovery.unique_squares << ' ' << recovery.unique_both << '\n';
}
