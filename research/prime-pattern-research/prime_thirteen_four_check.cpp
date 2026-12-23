// Independent four-moment test. Compile with C++17, -O3, assertions enabled.
// The argument is the minimum number of the original thirteen primes to retain.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <string>
#include <vector>

#ifdef NDEBUG
#error Enable assertions for this check
#endif

constexpr int center = 15113803;
constexpr int unit = 210;
constexpr int step = 143; // All coordinates are now in units of 210.
constexpr int limit = 1011;
using Counts = std::array<int, 13>;
using Points = std::vector<int>;
using Moments = std::array<int64_t, 4>;

int mod(int64_t n, int p) {
    int r = n % p;
    return r < 0 ? r+p : r;
}

bool prime(int n) {
    for (int d = 2; d*d <= n; ++d)
        if (n % d == 0)
            return false;
    return n > 1;
}

Moments sums(const Points& points) {
    Moments result{};
    for (int y : points) {
        int64_t power = 1;
        for (auto& entry : result) {
            power *= y;
            entry += power;
        }
    }
    return result;
}

// Apply the four moments to the counts of each allowed residue. For primes
// through 7 use unscaled offsets, then use offsets divided by 210.
std::vector<Counts> patterns(int p, int minimum) {
    std::vector<Counts> result;
    Counts counts{};
    auto enumerate = [&](auto& self, int r, int remaining, Moments totals) -> void {
        if (r == p) {
            if (remaining)
                return;
            for (auto s : totals)
                if (s % p)
                    return;
            result.push_back(counts);
            return;
        }
        const int scale = p < 11 ? 1 : unit;
        int max_count = (center + scale*r) % p ? remaining : 0;
        auto weight = sums({r});
        for (int k = 0; k <= max_count; ++k) {
            counts[r] = k;
            if (r || k >= minimum)
                self(self, r+1, remaining-k, totals);
            for (int j = 0; j < 4; ++j)
                totals[j] += weight[j];
        }
    };
    enumerate(enumerate, 0, 13, {});
    return result;
}

void check_small_primes() {
    // A polynomial stationary at every occupied residue gives a necessary
    // condition modulo p^2 (27 at p=3). The reference offsets are multiples
    // of p, so its required sum is zero.
    for (int p : {2, 3, 5, 7}) {
        int survivors = 0;
        for (auto counts : patterns(p, 0)) {
            Points occupied;
            for (int r = 1; r < p; ++r)
                if (counts[r])
                    occupied.push_back(r);
            if (occupied.empty()) {
                ++survivors;
                continue;
            }
            assert(occupied.size() <= 2);
            const int a = occupied.front(), b = occupied.back();
            const int modulus = p == 3 ? 27 : p*p;
            auto f = [&](int x) {
                if (a == b)
                    return x*x*(3*a - 2*x);
                return x*x*(3*x*x - 4*(a+b)*x + 6*a*b);
            };
            int total = 0;
            for (int r = 0; r < p; ++r) {
                if (!counts[r])
                    continue;
                for (int x = r; x < modulus; x += p)
                    assert((f(x)-f(r)) % modulus == 0);
                total += counts[r]*f(r);
            }
            assert(total % modulus);
        }
        assert(survivors == 1);
    }
}

// For t=y/143, the three columns 1, t, t^2−14 have diagonal Gram
// matrix (13,182,2002). Each row's squared projection length is <= 1.
bool permitted(int64_t y) {
    const int64_t d = step*step;
    const int64_t a = y*y - 14*d;
    return 154*d*d + 11*y*y*d + a*a <= 2002*d*d;
}

struct Value {
    int y;
    std::array<int, 3> residue;
};

using Cell = std::vector<Value>;
using Grid = std::array<std::array<Cell, 13>, 11>;
using Half = std::array<int16_t, 6>;
using Signature = std::array<int, 3>;

// For each half choose the counts modulo 13 first. Its residues modulo
// 11 were fixed by splitting the sorted list of residues modulo 11.
// Assign the mod-13 residues to slots, then fill the actual prime values.
template<class Emit>
void enumerate_half(const Grid& grid, const Points& slots, Counts available, Emit emit) {
    std::array<const Cell*, std::tuple_size_v<Half>> cells{};
    Half values{};
    auto fill = [&](auto& self, size_t i, Signature part) -> void {
        if (i == slots.size()) {
            emit(values, part);
            return;
        }
        for (const auto& v : *cells[i]) {
            if (i && slots[i] == slots[i-1] && v.y <= values[i-1])
                continue;
            values[i] = v.y;
            Signature next{};
            for (int j = 0; j < 3; ++j)
                next[j] = part[j] + v.residue[j];
            self(self, i+1, next);
        }
    };
    auto assign = [&](auto& self, size_t i) -> void {
        if (i == slots.size()) {
            fill(fill, 0, {});
            return;
        }
        for (int r = 0; r < 13; ++r) {
            const auto& cell = grid[slots[i]][r];
            if (!available[r] || cell.empty())
                continue;
            --available[r];
            cells[i] = &cell;
            self(self, i+1);
            ++available[r];
        }
    };
    assign(assign, 0);
}

// Each power sum is already fixed mod 143 for the two chosen histograms.
// Only its next digit base 143 must be stored. The inserted powers 2,3,4
// must sum to zero mod 143^2, because each removed term is divisible by 143.
int bucket(Signature part, int sign) {
    int key = 0;
    for (auto v : part)
        key = key*step + mod(sign*v, step*step)/step;
    return key;
}

struct Entry {
    Half values;
    int key;
    int previous;
};

struct Search {
    Points original;
    Grid grid;
    std::array<std::multimap<Moments, Points>, 14> removed;
    std::vector<int> heads = std::vector<int>(step*step*step, -1);
    std::vector<Entry> table;
    std::set<Points> answers;
    int64_t generated = 0, pairs = 0;
    std::ofstream alternatives;

    explicit Search(bool control) {
        int candidates = 0;
        for (int y = -limit; y <= limit; ++y) {
            if (!prime(center+unit*y) && !(control && (y == 22 || y == 770)))
                continue;
            ++candidates;
            if (y % step == 0) {
                original.push_back(y);
                continue;
            }
            auto powers = sums({y});
            Value value{y, {}};
            for (int j = 0; j < 3; ++j)
                value.residue[j] = mod(powers[j+1], step*step);
            grid[mod(y, 11)][mod(y, 13)].push_back(value);
        }
        assert(candidates == (control ? 545 : 543));
        assert(original.size() == 13);
        for (int i = 0; i < 13; ++i)
            assert(original[i] == (i-6)*step);
        for (int mask = 0; mask < 8192; ++mask) {
            Points missing, retained;
            for (int i = 0; i < 13; ++i)
                (mask & (1 << i) ? missing : retained).push_back(original[i]);
            removed[missing.size()].emplace(sums(missing), retained);
        }
    }

    void join(const Points& left, const Points& right, Counts a, Counts b) {
        table.clear();
        enumerate_half(grid, left, a, [&](Half values, Signature part) {
            ++generated;
            int key = bucket(part, 1);
            table.push_back({values, key, heads[key]});
            heads[key] = static_cast<int>(table.size())-1;
        });
        if (table.empty())
            return;
        enumerate_half(grid, right, b, [&](Half values, Signature part) {
            ++generated;
            for (int i = heads[bucket(part, -1)]; i != -1; i = table[i].previous) {
                const auto& first = table[i].values;
                if (!left.empty() && left.back() == right.front()
                       && first[left.size()-1] >= values.front())
                    continue;
                ++pairs;
                Points inserted(first.begin(), first.begin()+left.size());
                inserted.insert(inserted.end(), values.begin(), values.begin()+right.size());
                auto actual = sums(inserted);
                assert(actual[0] % step == 0);
                for (int j = 1; j < 4; ++j)
                    assert(actual[j] % (step*step) == 0);
                if (actual[2] % (step*step*step)) continue;
                // Equal first three powers. The fourth already agrees mod 143^2.
                auto key = actual;
                key[3] = 0;
                const auto& choices = removed[inserted.size()];
                for (auto p = choices.lower_bound(key); p != choices.end(); ++p) {
                    if (!std::equal(key.begin(), key.begin()+3, p->first.begin())) break;
                    Points complete = p->second;
                    complete.insert(complete.end(), inserted.begin(), inserted.end());
                    std::sort(complete.begin(), complete.end());
                    assert(std::adjacent_find(complete.begin(), complete.end()) == complete.end());
                    if (actual[3] != p->first[3]) {
                        if (alternatives.is_open()) {
                            alternatives << (actual[3]-p->first[3]) / (step*step);
                            for (int y : complete) alternatives << ' ' << y;
                            alternatives << '\n';
                        }
                        continue;
                    }
                    assert(sums(complete) == sums(original));
                    assert(answers.insert(complete).second);
                }
            }
        });
        for (const auto& entry : table)
            heads[entry.key] = -1;
    }

    void examine(Counts rows, Counts columns, int common) {
        rows[0] -= common;
        columns[0] -= common;
        Points slots;
        for (int r = 0; r < 11; ++r)
            slots.insert(slots.end(), rows[r], r);
        const size_t n = slots.size()/2;
        Points left(slots.begin(), slots.begin()+n);
        Points right(slots.begin()+n, slots.end());
        assert(left.size() <= std::tuple_size_v<Half> && right.size() <= std::tuple_size_v<Half>);
        Counts a{}, b{};
        auto split = [&](auto& self, int r, int k) -> void {
            if (r == 13) {
                if (k == 0)
                    join(left, right, a, b);
                return;
            }
            for (int i = 0; i <= std::min(k, columns[r]); ++i) {
                a[r] = i;
                b[r] = columns[r]-i;
                self(self, r+1, k-i);
            }
        };
        split(split, 0, static_cast<int>(n));
    }

    void run(int minimum, int maximum) {
        const auto rows = patterns(11, minimum);
        const auto columns = patterns(13, minimum);
        for (int common = maximum; common >= minimum; --common) {
            generated = pairs = 0;
            auto before = answers.size();
            int count = 0;
            for (auto a : rows)
                for (auto b : columns) {
                    if (std::min(a[0], b[0]) < common || a[0]+b[0]-common > 13)
                        continue;
                    ++count;
                    examine(a, b, common);
                }
            std::cout << "Retained, histogram pairs, halves, lifted matches, answers: "
                      << common << ' ' << count << ' ' << generated << ' '
                      << pairs << ' ' << answers.size()-before << std::endl;
        }
    }
};

int main(int argc, char** argv) {
    const int minimum = argc > 1 ? std::stoi(argv[1]) : 4;
    assert(minimum >= 2 && minimum <= 7);
    assert(permitted(limit) && !permitted(limit+1));
    check_small_primes();
    Search test(false);
    if (argc == 3) {
        test.alternatives.open(argv[2]);
        assert(test.alternatives);
    }
    test.run(minimum, 13);
    if (test.alternatives.is_open()) {
        test.alternatives.close();
        assert(test.alternatives);
    }
    assert(test.answers.count(test.original));
    for (const auto& row : test.answers) {
        for (int y : row)
            std::cout << center + unit*y << ' ';
        std::cout << '\n';
    }

    // Restore exactly the two composites in the known six-term exchange.
    // The altered input must reproduce this deliberately planted match.
    Search control(true);
    control.run(7, 7);
    Points planted{-858,-715,-572,-429,-286,-143,22,88,363,429,495,770,836};
    assert(control.answers.count(planted));
    std::cout << "Recovered the planted exchange.\n";
}
