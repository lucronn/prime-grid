// Independent one-original and disjoint searches. See prime_thirteen_single.md.
// stdout contains only the lexicographically sorted 12- or 13-position lift records.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <limits>
#include <map>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#ifdef NDEBUG
#error Enable assertions for the independent check
#endif

namespace {
constexpr int center = 15113803;
constexpr int unit = 210;
constexpr int period = 11 * 13;
constexpr int limit = 1011;
constexpr unsigned square = period * period;
constexpr unsigned cube = square * period;
constexpr unsigned fourth = cube * period;
using Counts = std::array<int, 13>;
using Line = std::array<int, 13>;
using Volume = std::uint64_t;

int mod(std::int64_t x, int m) {
    int r = int(x % m);
    return r < 0 ? r + m : r;
}

bool prime(int n) {
    for (int d = 2; d*d <= n; ++d)
        if (n % d == 0) return false;
    return n > 1;
}

Line original() {
    Line line{};
    for (int i = 0; i < 13; ++i) line[i] = (i - 6) * period;
    return line;
}

// Count all thirteen first. Drop a retained zero only after checking the moments.
std::vector<Counts> profiles(int p, int height, int kept) {
    Counts counts{};
    std::vector<Counts> found;
    auto visit = [&](auto& self, int i, int left) -> void {
        if (i == p) {
            if (left) return;
            for (int k = 1; k <= 4; ++k) {
                int sum = 0;
                for (int j = 0; j < p; ++j) {
                    int term = counts[j];
                    for (int t = 0; t < k; ++t) term *= j;
                    sum += term;
                }
                if (sum % p) return;
            }
            found.push_back(counts);
            found.back()[0] -= kept;
            return;
        }
        int capacity = (center + unit*i) % p ? height : 0;
        for (int n = (i == 0 ? kept : 0); n <= std::min(left, capacity); ++n) {
            counts[i] = n;
            self(self, i + 1, left - n);
        }
    };
    visit(visit, 0, 13);
    return found;
}

using Columns = std::array<std::vector<int>, 13>;

Columns available() {
    Columns cols;
    std::vector<int> retained;
    int total = 0;
    for (int y = -limit; y <= limit; ++y) {
        if (!prime(center + unit*y)) continue;
        if (y % period == 0) {
            retained.push_back(y);
        } else {
            cols[mod(y, 13)].push_back(y);
            ++total;
        }
    }
    assert(total == 530);
    auto line = original();
    assert(std::equal(line.begin(), line.end(), retained.begin(), retained.end()));
    return cols;
}

// Each side uses at most seven positions of each mod-11 class. Three bits
// per class therefore suffice, and class 10 is forbidden by divisibility.
unsigned tag(int residue) {
    assert(residue >= 0 && residue < 10);
    return 1u << (3*residue);
}
using Split = std::pair<unsigned, unsigned>;

std::vector<Split> splits(const Counts& row) {
    assert(row[10] == 0);
    std::vector<Split> found;
    auto visit = [&](auto& self, int i, int n, unsigned a, unsigned b) -> void {
        if (i == 10) {
            if (n == 6) found.emplace_back(a, b);
            return;
        }
        for (int k = 0; k <= row[i] && k + n <= 6; ++k)
            self(self, i + 1, n + k, a + k*tag(i), b + (row[i]-k)*tag(i));
    };
    visit(visit, 0, 0, 0, 0);
    return found;
}

struct Residues {
    unsigned s2, s3, s4;

    static unsigned add(unsigned a, unsigned b, unsigned m) {
        unsigned v = a + b;
        return v >= m ? v - m : v;
    }
    Residues operator+(Residues other) const {
        return {add(s2, other.s2, square), add(s3, other.s3, cube),
                add(s4, other.s4, fourth)};
    }
    Residues negative() const {
        return {s2 ? square - s2 : 0, s3 ? cube - s3 : 0, s4 ? fourth - s4 : 0};
    }
    bool operator==(Residues other) const {
        return s2 == other.s2 && s3 == other.s3 && s4 == other.s4;
    }
    unsigned hash() const {
        return s4 + 40503u*s3;
    }
};

Residues powers(std::int64_t y) {
    return {unsigned(mod(y*y, square)), unsigned(mod(y*y*y, cube)),
            unsigned(mod(y*y*y*y, fourth))};
}

struct Pair {
    Residues key;
    std::int16_t a, b;
};
using Block = std::vector<Pair>;
using Group = std::map<unsigned, Block>;
struct Groups {
    std::array<Group, 6> pairs;
    Group single;
};

// Each doubled class is a pair. When there are two singletons left,
// treat the two different classes as one ordered pair of classes.
Groups groups(const Counts& counts, const Columns& cols) {
    Groups result;
    int next = 0;
    auto extend = [&](int i, int j) {
        assert(next < 6);
        Group& group = result.pairs[next++];
        for (int a : cols[i]) {
            for (int b : cols[j]) {
                if (i == j && a >= b) continue;
                auto& options = group[tag(mod(a, 11)) + tag(mod(b, 11))];
                options.push_back({powers(a) + powers(b), std::int16_t(a), std::int16_t(b)});
            }
        }
    };
    std::vector<int> singles;
    for (int i = 0; i < 13; ++i) {
        if (counts[i] == 2) extend(i, i);
        if (counts[i] == 1) singles.push_back(i);
    }
    if (singles.size() == 1) {
        for (int y : cols[singles[0]])
            result.single[tag(mod(y, 11))].push_back({powers(y), std::int16_t(y), 0});
    } else if (!singles.empty()) {
        assert(singles.size() == 2);
        extend(singles[0], singles[1]);
    }
    assert(next == 6);
    return result;
}

struct Half {
    Volume size = 0;
    std::vector<std::array<const Block*, 3>> products;
};
using Catalog = std::unordered_map<unsigned, Half>;

// Cut by whole mod-13 groups. Tabulate volumes for each possible combination
// of mod-11 counts before deciding which cut to use for each pair of profiles.
Catalog catalog(const Groups& options, int mask, bool materialize) {
    std::array<const Group*, 3> selected{};
    int n = 0;
    for (int i = 0; i < 6; ++i)
        if (mask & (1 << i)) selected[n++] = &options.pairs[i];
    assert(n == 3);
    Catalog result;
    result.reserve(5005);
    for (const auto& [u, a] : *selected[0]) {
        for (const auto& [v, b] : *selected[1]) {
            for (const auto& [w, c] : *selected[2]) {
                auto& side = result[u + v + w];
                side.size += a.size() * b.size() * c.size();
                if (materialize) side.products.push_back({&a, &b, &c});
            }
        }
    }
    return result;
}

using Divisions = std::vector<std::vector<Split>>;

// The seventh position, if present, can use any occupied mod-11 class.
// Subtract its tag only if that digit is positive. Avoid materializing
// seven-position products, even during the scan.
struct Extension {
    Volume size = 0;
    std::array<std::pair<const Half*, const Block*>, 10> parts;
    int count = 0;

    Extension(const Catalog& catalog, const Group& single, unsigned labels) {
        if (single.empty()) {
            auto it = catalog.find(labels);
            if (it != catalog.end()) {
                size = it->second.size;
                parts[count++] = {&it->second, nullptr};
            }
            return;
        }
        for (const auto& [digit, block] : single) {
            if (!(labels & (7*digit))) continue;
            auto it = catalog.find(labels - digit);
            if (it == catalog.end()) continue;
            size += it->second.size * block.size();
            parts[count++] = {&it->second, &block};
        }
    }
};

std::map<int, std::vector<int>> choose_cuts(const Groups& options, const Divisions& rows) {
    std::vector<int> cut(rows.size());
    std::vector<Volume> best(rows.size(), std::numeric_limits<Volume>::max());
    // With a singleton the complementary cut puts it on the other side
    // of the three pairs. Both cuts must be priced.
    for (int mask = 1; mask < 63; ++mask) {
        if (__builtin_popcount(unsigned(mask)) != 3) continue;
        if (options.single.empty() && !(mask & 1)) continue;
        auto left = catalog(options, mask, false);
        auto right = catalog(options, 63 ^ mask, false);
        for (std::size_t h = 0; h < rows.size(); ++h) {
            Volume work = 0;
            for (auto [a, b] : rows[h]) {
                auto x = left.find(a);
                if (x == left.end()) continue;
                Extension y(right, options.single, b);
                if (y.size) work += x->second.size + y.size;
            }
            if (work < best[h]) {
                best[h] = work;
                cut[h] = mask;
            }
        }
    }
    std::map<int, std::vector<int>> result;
    for (std::size_t h = 0; h < cut.size(); ++h) result[cut[h]].push_back(int(h));
    return result;
}

template<class Visit>
void enumerate(const Half& side, Residues initial, Visit visit) {
    for (const auto& [first, second, third] : side.products) {
        for (const Pair& a : *first) {
            auto base = initial + a.key;
            for (const Pair& b : *second) {
                auto partial = base + b.key;
                for (const Pair& c : *third) visit(partial + c.key, a, b, c);
            }
        }
    }
}

template<class T>
std::array<T, 4> moments(const Line& line, bool actual) {
    std::array<T, 4> out{};
    for (int y : line) {
        T x = actual ? center + unit*y : y;
        T power = 1;
        for (auto& sum : out) {
            power *= x;
            sum += power;
        }
    }
    return out;
}

struct Task {
    int column, row;
    Split split;
};

struct Entry {
    Residues key;
    int previous;
    std::array<std::int16_t, 6> values;
};

struct Search {
    Line target;
    bool disjoint, price, filter;
    std::vector<int> heads;
    std::vector<std::uint64_t> bitmap;
    std::vector<Entry> table;
    std::map<Line, Task> hits;
    std::vector<Line> exact;
    Volume subsets = 0, visits = 0, joins = 0;
    Volume indexed = 0, largest = 0;

    Search(const Line& line, bool all_new, bool price_only, bool allow_filter)
        : target(line), disjoint(all_new), price(price_only), filter(all_new && allow_filter) {}

    void check(Line line, Task task) {
        int length = disjoint ? 13 : 12;
        auto end = line.begin() + length;
        std::sort(line.begin(), end);
        assert(std::adjacent_find(line.begin(), end) == end);
        for (int i = 0; i < length; ++i) {
            int y = line[i];
            assert(y % period && -limit <= y && y <= limit && prime(center + unit*y));
        }
        auto partial = moments<std::int64_t>(line, false);
        std::int64_t divisor = 1;
        for (auto sum : partial) {
            divisor *= period;
            assert(sum % divisor == 0);
        }
        auto inserted = hits.emplace(line, task);
        assert(inserted.second);
        auto goal = moments<std::int64_t>(target, false);
        if (!disjoint) {
            auto kept = goal[0] - partial[0];
            if (kept % period || kept < -6*period || kept > 6*period) return;
            line.back() = int(kept);
        }
        if (moments<std::int64_t>(line, false) != goal) return;
        assert(prime(center + unit*line.back()));
        assert(moments<__int128>(line, true) == moments<__int128>(target, true));
        std::sort(line.begin(), line.end());
        exact.push_back(line);
    }

    void join(const Half& small, const Extension& large, Task task) {
        ++joins;
        indexed += small.size;
        largest = std::max(largest, small.size);
        visits += small.size + large.size;
        subsets += small.size * large.size;
        if (price) return;
        assert(small.size <= 4000000);
        unsigned capacity = 1;
        while (capacity < small.size * 2) capacity *= 2;
        unsigned mask = capacity - 1;
        heads.assign(capacity, -1);
        // A second index uses 16 times as many slots but only one bit per
        // slot. Every matching key sets its bit before any probe starts.
        unsigned words = std::max(1u, capacity / 4);
        if (filter) bitmap.assign(words, 0);
        table.clear();
        if (small.size > table.capacity()) std::vector<Entry>().swap(table);
        table.reserve(small.size);
        enumerate(small, {}, [&](Residues key, const Pair& a, const Pair& b, const Pair& c) {
            Residues need = key.negative();
            unsigned hash = need.hash();
            if (filter) bitmap[(hash >> 6) & (words - 1)] |= std::uint64_t(1) << (hash & 63);
            int& head = heads[hash & mask];
            table.push_back({need, head, {a.a, a.b, b.a, b.b, c.a, c.b}});
            head = int(table.size()) - 1;
        });
        assert(table.size() == small.size);
        Volume seen = 0;
        auto probe = [&](const Half& side, const Pair& extra) {
            enumerate(side, extra.key, [&](Residues key, const Pair& a, const Pair& b, const Pair& c) {
                ++seen;
                unsigned hash = key.hash();
                if (filter && !(bitmap[(hash >> 6) & (words - 1)] &
                                (std::uint64_t(1) << (hash & 63)))) return;
                for (int i = heads[hash & mask]; i >= 0; i = table[i].previous) {
                    const Entry& e = table[i];
                    if (e.key == key) {
                        Line v{};
                        std::copy(e.values.begin(), e.values.end(), v.begin());
                        std::array<int, 7> other{a.a, a.b, b.a, b.b, c.a, c.b, extra.a};
                        std::copy(other.begin(), other.end(), v.begin() + 6);
                        check(v, task);
                    }
                }
            });
        };
        for (int i = 0; i < large.count; ++i) {
            auto [side, block] = large.parts[i];
            if (block) {
                for (const Pair& extra : *block) probe(*side, extra);
            } else {
                probe(*side, {});
            }
        }
        assert(seen == large.size);
    }
};

void scan(Search& search, bool pilot, const Task* replay = nullptr) {
    auto cols = available();
    int kept = search.disjoint ? 0 : 1;
    auto column_profiles = profiles(13, 2, kept);
    auto row_profiles = profiles(11, 4, kept);
    assert(column_profiles.size() == (search.disjoint ? 12 : 7));
    assert(row_profiles.size() == (search.disjoint ? 27 : 15));
    Divisions rows;
    for (const auto& r : row_profiles) rows.push_back(splits(r));
    for (int j = 0; j < int(column_profiles.size()); ++j) {
        if (replay && replay->column != j) continue;
        auto options = groups(column_profiles[j], cols);
        auto plans = choose_cuts(options, rows);
        for (const auto& [mask, tasks] : plans) {
            if (replay && std::find(tasks.begin(), tasks.end(), replay->row) == tasks.end())
                continue;
            auto left = catalog(options, mask, !search.price);
            auto right = catalog(options, 63 ^ mask, !search.price);
            for (int h : tasks) {
                if (replay && replay->row != h) continue;
                for (auto split : rows[h]) {
                    if (replay && replay->split != split) continue;
                    auto a = left.find(split.first);
                    if (a == left.end()) continue;
                    Extension b(right, options.single, split.second);
                    if (!b.size) continue;
                    if (!search.disjoint && a->second.size > b.size) {
                        Extension other(left, options.single, split.first);
                        search.join(*b.parts[0].first, other, {j, h, split});
                    } else {
                        search.join(a->second, b, {j, h, split});
                    }
                }
                if (pilot && !replay) return;
            }
        }
        if (!replay && !search.price)
            std::cerr << "mod-13 profile " << j + 1 << "/" << column_profiles.size()
                      << ", visits " << search.visits
                      << ", lifts " << search.hits.size() << '\n';
    }
}
} // namespace

int main(int argc, char** argv) {
    bool pilot = false, disjoint = false, price = false, allow_filter = true;
    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "--disjoint") disjoint = true;
        else if (arg == "--no-filter") allow_filter = false;
        else if (arg == "--pilot" && !price) pilot = true;
        else if (arg == "--price" && !pilot) price = true;
        else {
            std::cerr << "usage: single-check [--disjoint] [--no-filter] [--pilot | --price]\n";
            return 2;
        }
    }
    Search search(original(), disjoint, price, allow_filter);
    scan(search, pilot);
    if (price) {
        std::cerr << "price joins " << search.joins << ", visits " << search.visits
                  << ", indexed " << search.indexed << ", largest " << search.largest
                  << ", subsets " << search.subsets << '\n';
        return 0;
    }
    std::cerr << (pilot ? "pilot" : "full") << " joins " << search.joins
              << ", visits " << search.visits << ", subsets " << search.subsets
              << ", lifts " << search.hits.size() << ", exact " << search.exact.size() << '\n';
    for (const auto& [values, job] : search.hits) {
        for (int i = 0; i < (disjoint ? 13 : 12); ++i) std::cout << (i ? " " : "") << values[i];
        std::cout << '\n';
    }
    for (const auto& solution : search.exact) {
        std::cerr << "exact";
        for (int y : solution) std::cerr << ' ' << y;
        std::cerr << '\n';
    }
    if (pilot && search.hits.empty()) return 0;
    assert(!search.hits.empty());
    // Use the first surviving set, adding y=0 if one original was retained.
    const auto& [values, task] = *search.hits.begin();
    Line changed = values;
    std::sort(changed.begin(), changed.end());
    assert(changed != original());
    std::vector<Entry>().swap(search.table);
    std::vector<int>().swap(search.heads);
    std::vector<std::uint64_t>().swap(search.bitmap);
    Search positive(changed, disjoint, false, allow_filter);
    scan(positive, false, &task);
    assert(positive.joins == 1);
    assert(std::count(positive.exact.begin(), positive.exact.end(), changed) == 1);
    std::cerr << "positive check passed, visits " << positive.visits << '\n';
}
