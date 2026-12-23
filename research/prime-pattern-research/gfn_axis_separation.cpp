// Streaming full-grid filter for close logarithmic codes of admissible exponents.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>

using Word = std::uint64_t;
using Index = std::uint32_t;

struct AxisPower {
    Index prime{}, whole{};
    Word correction{};
};

struct Axis {
    Index value{}, count{};
    Word code{};
    std::array<AxisPower, 5> powers{};
};

struct Entry {
    Word code;
    Index id;

    bool operator<(const Entry &other) const {
        return code < other.code || (code == other.code && id < other.id);
    }

    bool operator==(const Entry &other) const {
        return code == other.code && id == other.id;
    }
};

struct Grid {
    unsigned width;
    std::vector<Axis> left, right;
    std::vector<bool> first;

    explicit Grid(unsigned size) : width(size), left(size), right(size), first(size*size) {
        for (auto *axis : {&left, &right}) {
            for (auto &x : *axis) {
                std::cin >> x.value >> x.count >> x.code;
                assert(x.count <= x.powers.size());
                for (unsigned i = 0; i < x.count; ++i) {
                    auto &p = x.powers[i];
                    std::cin >> p.prime >> p.whole >> p.correction;
                }
                assert(std::cin);
            }
        }
        std::vector<Word> sorted;
        sorted.reserve(first.size());
        for (const auto &x : left) {
            for (const auto &y : right) {
                Word d = Word(x.value)*y.value;
                assert(d < (Word(1) << 36) && sorted.size() < (1 << 23));
                sorted.push_back((d << 23) | sorted.size());
            }
        }
        std::sort(sorted.begin(), sorted.end());
        Word previous = 0;
        for (Word packed : sorted) {
            Word d = packed >> 23;
            if (d != previous) first[packed & ((1 << 23)-1)] = true;
            previous = d;
        }
    }

    template<class Emit>
    void visit(const Emit &emit) const {
        for (unsigned i = 0; i < width; ++i) {
            const auto &x = left[i];
            for (unsigned j = 0; j < width; ++j) {
                Index index = i*width+j;
                if (!first[index]) continue;
                const auto &y = right[j];
                unsigned shift = 4+__builtin_ctz(x.value)+__builtin_ctz(y.value);
                Index limit = 1u << (2*shift);
                Word code = x.code+y.code;
                std::array<AxisPower, 10> merged;
                unsigned a = 0, b = 0, n = 0;
                while (a < x.count || b < y.count) {
                    if (b == y.count || (a < x.count && x.powers[a].prime < y.powers[b].prime)) {
                        merged[n++] = x.powers[a++];
                    } else if (a == x.count || y.powers[b].prime < x.powers[a].prime) {
                        merged[n++] = y.powers[b++];
                    } else {
                        auto power = x.powers[a++];
                        Word combined = Word(power.whole)*y.powers[b++].whole;
                        power.whole = std::min<Word>(combined, 1u << 20);
                        code += power.correction;
                        merged[n++] = power;
                    }
                }
                assert(n <= 9 && shift <= 10);
                // The extra admissible 385 is the sole value above the s=4 limit.
                const Index upper = std::max(limit-1, 385u);
                auto subsets = [&](auto &self, unsigned start, Index product, Word key, Index mask) -> void {
                    if (product < limit || product == 385) emit(Entry{key, (index << 9) | mask});
                    for (unsigned k = start; k < n; ++k) {
                        Word u = Word(product)*merged[k].whole;
                        if (u <= upper) {
                            self(self, k+1, Index(u), key+merged[k].correction, mask | (1u << k));
                        }
                    }
                };
                subsets(subsets, 0, 1, code, 0);
            }
        }
    }
};

// Emit each point which has a neighbor within the prescribed radius.
template<class Output>
void close_points(std::vector<Entry> &rows, Word radius, Entry &last, bool &sent, const Output &out) {
    std::sort(rows.begin(), rows.end());
    for (Entry item : rows) {
        bool close = last.code && item.code-last.code <= radius;
        if (close) {
            if (!sent) out(last);
            out(item);
        }
        sent = close;
        last = item;
    }
}

int main() {
    unsigned size, bits;
    Word radius;
    std::cin >> size >> bits >> radius;
    assert(size <= 2400 && 8 <= bits && bits <= 28);
    Grid grid(size);
    bool small = size < 2400;
    const unsigned low = 64-bits;
    const Word mask = (Word(1) << low)-1;
    assert(radius < mask);
    auto boundary = [&](Word key) {
        Word off = key & mask;
        return off <= radius || mask-off <= radius;
    };
    std::array<Index, 256> capacity{};
    std::vector<bool> repeated(1u << bits);
    std::vector<Entry> reference;
    Word total = 0;
    {
        std::vector<bool> seen(1u << bits);
        grid.visit([&](Entry entry) {
            auto code = entry.code;
            assert(code > 25 && ~code > 25);
            auto slot = code >> low;
            auto &cap = capacity[code >> 56];
            if (seen[slot]) {
                cap += repeated[slot] ? 1 : 2;
                repeated[slot] = true;
            }
            seen[slot] = true;
            cap += boundary(code);
            ++total;
            if (small) reference.push_back(entry);
        });
    }
    Entry last{};
    bool sent = false;
    std::vector<Entry> oracle, observed;
    if (small) {
        close_points(reference, radius, last, sent, [&](Entry e) { oracle.push_back(e); });
        last = {};
        sent = false;
    }
    Word output = 0, filtered = 0;
    unsigned groups = 0;
    for (unsigned first = 0; first < 256;) {
        unsigned end = first+1;
        Word cap = capacity[first];
        while (end < 256 && cap+capacity[end] <= (small ? 1200 : 4200000)) cap += capacity[end++];
        std::vector<Entry> rows;
        rows.reserve(cap);
        grid.visit([&](Entry entry) {
            auto block = entry.code >> 56;
            if (block < first || block >= end) return;
            if (repeated[entry.code >> low] || boundary(entry.code)) rows.push_back(entry);
        });
        assert(rows.size() <= cap);
        filtered += rows.size();
        close_points(rows, radius, last, sent, [&](Entry e) {
            if (small) observed.push_back(e);
            else std::cout << e.code << ' ' << e.id << '\n';
            ++output;
        });
        first = end;
        ++groups;
    }
    if (small) assert(oracle == observed && !oracle.empty() && groups > 1);
    std::cerr << "Grid " << size << " products " << std::count(grid.first.begin(), grid.first.end(), true)
              << " variants " << total << " filtered " << filtered << " groups " << groups
              << " outputs " << output << '\n';
}
