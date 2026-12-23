// Necessary sharing of a raw accumulator in a two-chunk prime-test transform.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>

#ifdef NDEBUG
#error Run with assertions.
#endif

#include "gfn_discovery_byte_expansion.hpp"

namespace {
using namespace byte_expansion;
constexpr int alphabet = 2*radius+1;
constexpr int width = 32;
using Row = std::array<int, width>;

// Exact digit sets. A 32-bit mask permits some false positives in the
// index only; every remaining match is checked on the original digits.
struct Choices {
    uint32_t first, count, positive, negative;
};

uint32_t bit(int digit) {
    return uint32_t(1) << (unsigned(digit) % 32);
}

struct Table {
    std::vector<short> values;
    std::vector<std::array<Choices,4>> data;
    std::vector<int> weights;
    std::vector<uint32_t> covered;
    std::array<int, width> targets;

    Table(int q, const std::array<int,width>& reduced, const std::vector<int>& family)
        : targets(reduced) {
        values.reserve(family.size()*width*16);
        data.reserve(family.size()*width);
        for (int w : family) {
            uint32_t valid = 0;
            for (int i = 0; i < width; ++i) {
                auto options = expansions(q,w,targets[i]);
                std::array<Choices,4> record{};
                if (!options.empty()) valid |= uint32_t(1) << i;
                for (int j = 0; j < 4; ++j) {
                    auto& item = record[j];
                    item.first = uint32_t(values.size());
                    for (auto& digits : options) {
                        short d = short(digits[j]);
                        if ((item.positive & bit(d)) &&
                            std::find(values.begin()+item.first,values.end(),d) != values.end()) continue;
                        values.push_back(d);
                        item.positive |= bit(d);
                        item.negative |= bit(-d);
                    }
                    item.count = uint32_t(values.size())-item.first;
                }
                data.push_back(record);
            }
            weights.push_back(w);
            covered.push_back(valid);
        }
    }

    const Choices& get(int code, int target) const {
        return data[(code/4)*width+std::abs(target)-1][code%4];
    }

    // Code = 4 * weight index + digit. Signed target indices are one-based.
    std::vector<int> eligible(const Row& row) const {
        uint32_t needed = 0;
        for (int t : row) needed |= uint32_t(1) << (std::abs(t)-1);
        std::vector<int> codes;
        for (int i = 0; i < int(weights.size()); ++i)
            if ((covered[i]&needed) == needed)
                for (int j = 0; j < 4; ++j) codes.push_back(4*i+j);
        return codes;
    }

    template <class Visit>
    void each(int code, int target, Visit visit) const {
        auto& set = get(code,target);
        for (uint32_t i = set.first; i < set.first+set.count; ++i)
            visit(target < 0 ? -values[i] : values[i]);
    }

    uint32_t mask(int code, int target) const {
        auto& set = get(code,target);
        return target < 0 ? set.negative : set.positive;
    }

    bool compatible(int a, const Row& x, int b, const Row& y, int sign) const {
        for (int i = 0; i < width; ++i) {
            if (!(mask(a,x[i]) & mask(b,sign*y[i]))) return false;
            bool found = false;
            each(a,x[i],[&](int u) {
                each(b,sign*y[i],[&](int v) { found |= u == v; });
            });
            if (!found) return false;
        }
        return true;
    }
};

using Filter = std::array<uint32_t,8>;

struct Entry {
    uint32_t third, fourth;
    int code;
};

struct Index {
    const Table& table;
    Row row;
    std::array<int,4> probes;
    std::vector<int> begin;
    std::vector<Entry> entries;
    std::vector<Filter> filters;

    Filter signature(int code, const Row& target, int sign) const {
        Filter result{};
        constexpr int order[] = {8,10,17,19,12,13,15,16};
        for (int j = 0; j < 8; ++j) result[j] = table.mask(code,sign*target[order[j]]);
        return result;
    }

    template <typename Visit>
    void keys(int code, const Row& target, int sign, Visit visit) const {
        table.each(code,sign*target[probes[0]],[&](int a) {
            table.each(code,sign*target[probes[1]],[&](int b) {
                visit((a+radius)*alphabet+b+radius);
            });
        });
    }

    Index(const Table& t, Row x, const std::vector<int>& codes, std::array<int,4> probes)
        : table(t), row(x), probes(probes), begin(alphabet*alphabet+1) {
        for (int code : codes)
            keys(code,x,1,[&](int k) { ++begin[k+1]; });
        for (size_t i = 1; i < begin.size(); ++i) begin[i] += begin[i-1];
        entries.resize(begin.back());
        auto next = begin;
        filters.resize(4*t.weights.size());
        for (int code : codes) {
            Entry entry{t.mask(code,x[probes[2]]),t.mask(code,x[probes[3]]),code};
            filters[code] = signature(code,x,1);
            keys(code,x,1,[&](int k) { entries[next[k]++] = entry; });
        }
    }

    // Count distinct pairs of digit slots permitting at least one match,
    // retaining one concrete example per slot pair and sign.
    int query(const Row& y, const std::vector<int>& codes, bool report) const {
        int count = 0;
        for (int sign : {-1,1}) {
            bool seen[4][4]{};
            for (int b : codes) {
                auto third = table.mask(b,sign*y[probes[2]]);
                auto fourth = table.mask(b,sign*y[probes[3]]);
                const auto filter = signature(b,y,sign);
                keys(b,y,sign,[&](int k) {
                    for (int p = begin[k]; p < begin[k+1]; ++p) {
                        auto& candidate = entries[p];
                        if (!(candidate.third & third) || !(candidate.fourth & fourth)) continue;
                        int a = candidate.code;
                        bool pass = true;
                        for (int j = 0; j < 8; ++j) pass &= bool(filters[a][j] & filter[j]);
                        if (!pass) continue;
                        bool possible = true;
                        for (int i = 0; i < width; ++i) {
                            if (!(table.mask(a,row[i]) & table.mask(b,sign*y[i]))) {
                                possible = false;
                                break;
                            }
                        }
                        if (!possible) continue;
                        if (seen[a%4][b%4] || !table.compatible(a,row,b,y,sign)) continue;
                        seen[a%4][b%4] = true;
                        ++count;
                        if (report)
                            std::cout << "hit " << table.weights[a/4] << ' ' << a%4 << ' '
                                      << table.weights[b/4] << ' ' << b%4 << ' ' << sign << '\n';
                    }
                });
            }
        }
        return count;
    }
};

void controls() {
    int checked = 0;
    for (Int q = 1; q <= 36; ++q)
        for (Int a = 0; a <= q; ++a)
            for (Int c = -q; c <= q; c += 3)
                for (Int h = 0; h <= q/2+1; h += 2) {
                    std::vector<int> actual, expected;
                    intervals(q,a,c,q+7,h,actual);
                    for (int x = 0; x <= q+7; ++x)
                        if (std::abs(center(a*x+c,q)) <= h) expected.push_back(x);
                    assert(expected == actual);
                    ++checked;
                }
    for (int i = -limit; i <= limit; ++i) {
        int count = 0;
        digits(i,[&](int a, int b) {
            assert(a+radix*b == i && std::abs(a) <= radius && std::abs(b) <= radius);
            ++count;
        });
        assert(count == 1+(i%radix == radius || i%radix == -radius ?
                          int(std::abs(i) <= radix*radius-radius) : 0));
    }
    std::cout << "intervals " << checked << '\n';
}

void scan(int q, int count) {
    std::array<int,width> targets{};
    for (auto& v : targets) std::cin >> v;
    std::vector<int> weights(count);
    for (auto& w : weights) std::cin >> w;
    Table table(q,targets,weights);
    for (int dir = 0; dir < 2; ++dir) {
        std::array<Row,8> matrix{};
        for (auto& row : matrix)
            for (int& t : row) {
                std::cin >> t;
                assert(t && std::abs(t) <= width);
            }
        auto reference = table.eligible(matrix[0]);
        assert(!reference.empty());
        std::array<int,4> probes = dir == 0 ? std::array<int,4>{9,20,14,30}
                                            : std::array<int,4>{9,18,11,26};
        Index index(table,matrix[0],reference,probes);
        // Try one full four-byte decoder against itself for all four slots.
        std::vector<int> sample(reference.begin(),reference.begin()+4);
        Index control(table,matrix[0],sample,probes);
        assert(control.query(matrix[0],sample,false) >= 4);
        std::cout << "field " << q << ' ' << dir << ' ' << count << ' ' << reference.size()/4
                  << ' ' << index.entries.size() << std::endl;
        for (int j = 1; j < 8; ++j) {
            auto other = table.eligible(matrix[j]);
            int matches = index.query(matrix[j],other,true);
            std::cout << "row " << j << ' ' << other.size()/4 << ' ' << matches << std::endl;
        }
    }
}
} // namespace

int main() {
    controls();
    int q, count;
    while (std::cin >> q >> count) scan(q,count);
}
