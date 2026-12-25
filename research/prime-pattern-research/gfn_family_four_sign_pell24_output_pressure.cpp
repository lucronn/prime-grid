// Exact intersection of four unshifted, rational rank-three output spaces
// containing no coordinate axis. Supply output_spaces.py --table as argv[1]
// and the four-field masks from output_pressure.py on standard input.
// Each result is a field mask followed by six positive multipliers.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <vector>

#ifdef NDEBUG
#error Enable exact checks
#endif

namespace {
using Integer = std::int64_t;
using Vector = std::array<int,6>;
using Normal = std::array<int,5>;
using Target = std::array<Integer,5>;
constexpr Normal fields{2070,2067,2049,2015,2010};
constexpr Vector tails{2105,2102,2097,2090,2084,2081};
constexpr int limit = 2615;

struct Pattern {
    Normal first;
    std::vector<Normal> seconds;
};

// For a four-slot target x any annihilating normal n satisfies
// gcd(other three entries)/gcd(x) | n_i. Above four this forces n_i=0.
int bucket(const Target& x) {
    Integer left = std::gcd(x[1],x[2]), right = std::gcd(x[3],x[4]);
    Integer common = std::gcd(left,right);
    int key = 0;
    for (int i = 1; i <= 4; ++i) {
        Integer others = std::gcd(i <= 2 ? right : left, x[1+((i-1)^1)]);
        int required = int(std::min<Integer>(5,others/common));
        key = key*5+required-1;
    }
    return key;
}

struct Table {
    std::vector<Pattern> patterns;
    std::array<std::vector<int>,625> by_divisor;

    explicit Table(const char* path) {
        std::ifstream input(path);
        std::map<Normal,std::set<Normal>> links;
        Normal a{}, b{};
        int total = 0, kept = 0;
        while (input >> a[1] >> a[2] >> a[3] >> a[4]) {
            for (int& x : b) input >> x;
            assert(input);
            ++total;
            // A coordinate axis lies in the space iff its entries
            // in both annihilating normals vanish.
            bool axis = false;
            for (int i = 0; i < 5; ++i) axis |= !a[i] && !b[i];
            if (axis) continue;
            for (int x : a) assert(std::abs(x) <= 4);
            for (int x : b) assert(std::abs(x) <= 4);
            assert(b[0] && links[a].insert(b).second);
            ++kept;
        }
        assert(input.eof() && total == 28100 && kept == 26080 && links.size() == 1036);
        for (const auto& [first,seconds] : links) {
            for (int k = 0; k < 625; ++k) {
                int code = k;
                bool valid = true;
                for (int i = 4; i >= 1; --i) {
                    if (first[i]%(1+code%5)) valid = false;
                    code /= 5;
                }
                if (valid) by_divisor[k].push_back(int(patterns.size()));
            }
            patterns.push_back({first,{seconds.begin(),seconds.end()}});
        }
    }
};

Integer known_dot(const Normal& n, const Target& x) {
    return n[1]*x[1]+n[2]*x[2]+n[3]*x[3]+n[4]*x[4];
}

struct Pivot {
    Normal slots{};
    Normal step{};
    Target weights{};
    bool fixed;

    Pivot(int field, int pivot, int missing) : fixed(pivot == missing) {
        // If the pivot itself is missing, isolate a known coefficient
        // instead. That entire test is independent of the missing slot.
        slots[0] = fixed ? int(pivot == 0) : missing;
        int next = 1;
        for (int i = 0; i < 6; ++i)
            if (i != slots[0] && i != pivot) slots[next++] = i;
        assert(next == 5);
        Normal den{};
        Integer common = 1;
        for (int j = 0; j < 5; ++j) {
            int t = tails[slots[j]], d = t-field;
            den[j] = d/std::gcd(d,t-tails[pivot]);
            common = std::lcm(common, Integer(den[j]));
        }
        // Clear all five denominators over Q. Each term is bounded
        // by 4*24*95^5*2615, including a normal coefficient.
        static_assert(5LL*4*24*95*95*95*95*95*limit < INT64_MAX);
        for (int j = 0; j < 5; ++j) {
            int t = tails[slots[j]];
            weights[j] = common*(t-tails[pivot])/(t-field);
            Integer other = 1;
            for (int k = 0; k < 5; ++k) if (k != j) other = std::lcm(other,Integer(den[k]));
            int d = den[j]/int(std::gcd(other,Integer(den[j])));
            step[j] = d/std::gcd(d,12);
        }
    }

    // In each projected space the second normal determines one
    // multiplier exactly. A match on a fixed row permits all values.
    bool collect(const Table& table, const Vector& v, int stride, int room,
                 std::set<int>& out) const {
        Target x{};
        for (int i = 1; i < 5; ++i) {
            int value = v[slots[i]];
            if (value%step[i]) return false;
            x[i] = weights[i]*value;
        }
        for (int index : table.by_divisor[bucket(x)]) {
            const Pattern& group = table.patterns[index];
            if (known_dot(group.first,x)) continue;
            for (const auto& n : group.seconds) {
                Integer den = n[0]*weights[0], num = -known_dot(n,x);
                if (fixed) {
                    if (num == den*v[slots[0]]) return true;
                } else if (!(num%den)) {
                    Integer value = num/den;
                    if (0 < value && value <= room && !(value%stride))
                        out.insert(int(value));
                }
            }
        }
        return false;
    }
};

struct Search {
    explicit Search(const Table& lookup) : table(lookup) {}

    const Table& table;
    std::array<std::vector<Pivot>,5> rows;
    int missing = 0;
    Vector step{}, v{};
    std::set<Vector> hits;
    Integer projections = 0, settings = 0;

    void intersect(int room) {
        ++projections;
        settings += room/step[missing];
        std::set<int> live;
        bool any = true;
        for (int f = 4; f >= 0; --f) {
            if (rows[f].empty()) continue;
            std::set<int> found;
            bool all = false;
            for (const auto& pivot : rows[f]) {
                if (pivot.collect(table,v,step[missing],room,found)) {
                    all = true;
                    break;
                }
            }
            if (all) continue;
            if (any) live.swap(found);
            else for (auto it = live.begin(); it != live.end();) {
                if (found.count(*it)) ++it;
                else it = live.erase(it);
            }
            if (live.empty()) return;
            any = false;
        }
        if (any) for (int x = step[missing]; x <= room; x += step[missing]) live.insert(x);
        for (int x : live) {
            v[missing] = x;
            hits.insert(v);
        }
    }

    void visit(int i, int spare) {
        if (i == 6) {
            intersect(spare+step[missing]);
            return;
        }
        if (i == missing) return visit(i+1,spare);
        for (int extra = 0; extra <= spare; extra += step[i]) {
            v[i] = step[i]+extra;
            visit(i+1,spare-extra);
        }
    }

    void scan(int mask, const Vector& divisors) {
        step = divisors;
        missing = int(std::min_element(step.begin(),step.end())-step.begin());
        for (int f = 0; f < 5; ++f) {
            rows[f].clear();
            if (mask & (1 << f))
                for (int h = 0; h < 6; ++h) rows[f].emplace_back(fields[f],h,missing);
        }
        visit(0,limit-std::accumulate(step.begin(),step.end(),0));
    }
};
} // namespace

#ifndef PELL_PRESSURE_LIBRARY
// At P=2070, pivot A, the five target coefficients are all -24.
// Vary each tail in turn. Direct substitution has no denominator
// filters and uses only the sums of the other four entries.
void controls(const Table& table) {
    constexpr Vector planted{1,256,81,32,16,11};
    for (int missing = 0; missing < 6; ++missing) {
        int room = limit-std::accumulate(planted.begin(),planted.end(),0)+planted[missing];
        Pivot row(2070,0,missing);
        std::set<int> found, expected;
        bool fixed = row.collect(table,planted,1,room,found);
        assert(fixed == (missing == 0));
        if (fixed) continue;
        for (const auto& group : table.patterns) {
            if (std::accumulate(group.first.begin(),group.first.end(),0)) continue;
            for (const auto& n : group.seconds) {
                int other = std::accumulate(n.begin()+1,n.end(),0);
                for (int y = 1; y <= room; ++y)
                    if (n[0]*y+planted[missing]*other == 0) expected.insert(y);
            }
        }
        assert(expected.count(planted[missing]) && int(expected.size()) < room);
        assert(found == expected);
    }
}

int main(int argc, char** argv) {
    assert(argc == 2);
    Table table(argv[1]);
    controls(table);
    std::map<int,std::set<Vector>> groups;
    int mask, count = 0;
    while (std::cin >> mask) {
        assert(mask > 0 && mask < 32 && __builtin_popcount(mask) == 4);
        Vector step{};
        for (int& x : step) {
            std::cin >> x;
            assert(std::cin && x > 0);
        }
        assert(groups[mask].insert(step).second);
        ++count;
    }
    assert(std::cin.eof() && count == 82);
    Integer projections = 0, settings = 0;
    for (const auto& [key,masks] : groups) {
        Search job(table);
        for (const Vector& step : masks) job.scan(key,step);
        projections += job.projections;
        settings += job.settings;
        std::cerr << "Mask, divisors, projected, settings, distinct matches "
                  << key << ' ' << masks.size() << ' ' << job.projections << ' '
                  << job.settings << ' ' << job.hits.size() << '\n';
        for (const Vector& hit : job.hits) {
            std::cout << key;
            for (int x : hit) std::cout << ' ' << x;
            std::cout << '\n';
        }
    }
    assert(projections == 2'340'951 && settings == 78'558'185);
}
#endif
