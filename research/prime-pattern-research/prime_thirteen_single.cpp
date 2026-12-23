// Whole columns modulo 11, four disjoint blocks, exact recombination.
// See prime_thirteen_single.md. Compile as C++17 with assertions.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <string>
#include <vector>

#ifdef NDEBUG
#error Enable assertions
#endif

using Count = int64_t;
using Values = std::vector<int>;
using Powers = std::array<Count, 4>;
using Mask = uint64_t;
using Counts = std::map<Mask, Count>;
constexpr int period = 143;
constexpr int cube = period*period*period, fourth = period*cube;
constexpr int row_count = 11;
using Rows = std::array<Values, row_count>;

int mod(Count n, int p) {
    int r = int(n % p);
    return r < 0 ? r+p : r;
}

Powers sums(const Values& values) {
    Powers result{};
    for (Count y : values) {
        Count power = 1;
        for (auto& v : result) {
            power *= y;
            v += power;
        }
    }
    return result;
}

// Base-eight digits 0, 1 or 2 count the entries in each mod-13 class.
// A negative digit borrows, setting bit 2 of the first deficient digit.
constexpr Mask unit(int r) { return Mask{1} << (3*r); }
constexpr Mask high_bits = 4*((unit(13)-1)/7);
bool fits(Mask part, Mask full) { return !((full-part) & high_bits); }

Mask shape(const Values& vals) {
    Mask m = 0;
    for (int y : vals) m += unit(mod(y, 13));
    return m;
}

struct Cut {
    Values first, second;
};

std::vector<Cut> cuts(const Values& slots, int low, int high) {
    Values distinct = slots;
    distinct.erase(std::unique(distinct.begin(), distinct.end()), distinct.end());
    std::vector<Cut> out;
    for (int bits = 1; bits < (1 << distinct.size())-1; ++bits) {
        Cut cut;
        for (int r : slots) {
            auto pos = std::find(distinct.begin(), distinct.end(), r)-distinct.begin();
            (bits & (1 << pos) ? cut.first : cut.second).push_back(r);
        }
        int n = int(cut.first.size());
        if (low <= n && n <= high && (2*n != int(slots.size()) || (bits & 1)))
            out.push_back(cut);
    }
    return out;
}

struct Plan {
    Cut cut;
    Count visits = INT64_MAX, volume = 0, largest = 0;
    int joins = 0;
};

// Each row contributes all multisets of up to four entries. Introducing
// positions one at a time counts subsets without ordering duplicates.
Plan choose_cut(const Rows& choices, const Values& rows, Mask full) {
    std::array<Counts, row_count> single;
    for (int r = 0; r < row_count; ++r) {
        int n = int(std::count(rows.begin(), rows.end(), r));
        if (!n) continue;
        Counts ways[5];
        ways[0][0] = 1;
        for (int y : choices[r]) {
            Mask bit = unit(mod(y, 13));
            for (int i = n; i; --i)
                for (auto [key, size] : ways[i-1])
                    if (fits(key+bit, full)) ways[i][key+bit] += size;
        }
        single[r] = std::move(ways[n]);
    }
    auto capacities = [&](const Values& slots) {
        Counts c{{0, 1}};
        int last = -1;
        for (int r : slots) {
            if (r == last) continue;
            last = r;
            Counts next;
            for (auto [a, n] : c)
                for (auto [b, m] : single[r])
                    if (fits(a+b, full)) next[a+b] += n*m;
            c.swap(next);
        }
        return c;
    };
    Plan best;
    for (const auto& cut : cuts(rows, 6, 6)) {
        Counts left = capacities(cut.first), right = capacities(cut.second);
        Plan plan{cut, 0};
        for (auto [key, a] : left) {
            auto match = right.find(full-key);
            if (match == right.end()) continue;
            Count b = match->second;
            plan.visits += a+b;
            plan.volume += a*b;
            plan.largest = std::max(plan.largest, std::min(a,b));
            ++plan.joins;
        }
        assert(best.visits == INT64_MAX || best.volume == plan.volume);
        if (plan.visits < best.visits) best = plan;
    }
    assert(best.visits != INT64_MAX);
    return best;
}

struct Key {
    int fourths, cubes;
};
int reduce(int x, int p) { return x >= p ? x-p : x; }
Key add(Key a, Key b) {
    return {reduce(a.fourths+b.fourths, fourth), reduce(a.cubes+b.cubes, cube)};
}

struct Piece {
    Key key;
    std::array<int16_t,4> values;
};
using List = std::vector<Piece>;
using Parts = std::map<Mask, List>;

Parts blocks(const Rows& choices, const Values& slots, Mask full, int sign) {
    Parts result;
    assert(slots.size() <= 4);
    Piece part{};
    auto visit = [&](auto& self, size_t i, Mask mask, Key key) -> void {
        if (i == slots.size()) {
            part.key = key;
            result[mask].push_back(part);
            return;
        }
        for (Count y : choices[slots[i]]) {
            if (i && slots[i] == slots[i-1] && y <= part.values[i-1]) continue;
            Mask next = mask+unit(mod(y, 13));
            if (!fits(next, full)) continue;
            part.values[i] = int16_t(y);
            Key term{mod(sign*y*y*y*y, fourth), mod(sign*y*y*y, cube)};
            self(self, i+1, next, add(key, term));
        }
    };
    visit(visit, 0, 0, {});
    return result;
}

// A given pair of lists generates a rectangular range of half-selections.
// Keep the lists and recover values by ordinal only after a modular hit.
struct Rect {
    const List *a, *b;
    Count start;
};
struct Side {
    std::vector<Rect> rects;
    Count size = 0;
    void write(Values& result, Count pos) const {
        for (const auto& rect : rects) {
            Count idx = pos-rect.start;
            Count width = rect.b->size();
            if (idx >= Count(rect.a->size())*width) continue;
            assert(idx >= 0);
            for (const auto* piece : {&rect.a->at(idx/width), &rect.b->at(idx%width)})
                for (int y : piece->values)
                    if (y) result.push_back(y);
            return;
        }
        assert(false);
    }

    template<class Visit> void each(Visit visit) const {
        Count pos = 0;
        for (const auto& rect : rects) {
            assert(pos == rect.start);
            for (const auto& a : *rect.a)
                for (const auto& b : *rect.b)
                    visit(add(a.key, b.key), pos++);
        }
        assert(pos == size);
    }
};

struct Half {
    Parts left, right;
    std::map<Mask, Side> sides;
    Half(const Rows& choices, const Values& slots, Mask full, int sign) {
        auto ways = cuts(slots, int(slots.size())-4, int(slots.size())/2);
        assert(!ways.empty());
        const auto& cut = *std::max_element(ways.begin(), ways.end(),
            [](const Cut& a, const Cut& b){ return a.first.size() < b.first.size(); });
        left = blocks(choices, cut.first, full, sign);
        right = blocks(choices, cut.second, full, sign);
        for (const auto& [a, first] : left)
            for (const auto& [b, second] : right) {
                if (!fits(a+b, full)) continue;
                auto& side = sides[a+b];
                side.rects.push_back({&first, &second, side.size});
                side.size += Count(first.size())*second.size();
            }
    }
};

struct Entry {
    Key key;
    int previous;
};
using Lists = std::vector<Values>;
struct Search {
    struct Bucket {
        unsigned flags;
        int head;
    };
    std::vector<Bucket> buckets;
    std::vector<Entry> entries;
    Count hits = 0, visits = 0, volume = 0;
    Lists lifted;

    void join(const Side& a, const Side& b) {
        assert(a.size <= b.size && a.size < 8000000);
        visits += a.size+b.size;
        volume += a.size*b.size;
        unsigned width = 1024;
        while (width < a.size) width *= 2;
        buckets.assign(width, {});
        entries.resize(a.size+1);
        // Equal keys always set the same bit. Keep the whole chain even
        // on collisions, and compare both residues before decoding.
        auto hash = [](Key k) {
            return 223U*unsigned(k.fourths)+171439U*unsigned(k.cubes);
        };
        a.each([&](Key k, Count pos) {
            unsigned h = hash(k);
            auto& bucket = buckets[h & (width-1)];
            bucket.flags |= 1u << (h >> 27);
            entries[pos+1] = {k, bucket.head};
            bucket.head = int(pos+1);
        });
        b.each([&](Key k, Count pos) {
            unsigned h = hash(k);
            const auto& bucket = buckets[h & (width-1)];
            if (!(bucket.flags & (1u << (h >> 27)))) return;
            for (int i = bucket.head; i; i = entries[i].previous) {
                const auto& v = entries[i].key;
                if (k.cubes != v.cubes || k.fourths != v.fourths) continue;
                ++hits;
                Values y;
                a.write(y, i-1);
                b.write(y, pos);
                auto s = sums(y);
                assert(!(s[0] % period || s[2] % cube || s[3] % fourth));
                if (s[1] % (period*period)) continue;
                std::sort(y.begin(), y.end());
                lifted.push_back(y);
            }
        });
    }

    void run(const Rows& choices, const Plan& plan, Mask full) {
        Half a(choices, plan.cut.first, full, 1);
        Half b(choices, plan.cut.second, full, -1);
        auto start = visits, initial = volume;
        for (const auto& [mask, left] : a.sides) {
            auto it = b.sides.find(full-mask);
            if (it == b.sides.end()) continue;
            const auto& right = it->second;
            if (left.size <= right.size) join(left, right);
            else join(right, left);
        }
        assert(visits-start == plan.visits && volume-initial == plan.volume);
    }
};

Lists read(int n, int keep) {
    Lists result;
    for (int i = 0; i < n; ++i) {
        Values row(13);
        for (auto& y : row) std::cin >> y;
        if (keep && row.front() != 0) continue;
        row.erase(row.begin(), row.begin()+keep);
        result.push_back(row);
    }
    return result;
}

Lists complete(const Lists& lifted, int keep, const Powers& target) {
    Lists found;
    for (auto z : lifted) {
        if (keep) z.push_back(0);
        for (int i = -6*keep; i <= 6*keep; ++i) {
            if (keep) z.back() = i*period;
            if (sums(z) == target) {
                auto copy = z;
                std::sort(copy.begin(), copy.end());
                found.push_back(copy);
            }
        }
    }
    return found;
}

int main(int argc, char** argv) {
    if (argc < 3 || argc > 5) return 1;
    int keep = std::stoi(argv[1]);
    assert(keep == 0 || keep == 1);
    bool price = std::string(argv[2]) == "price";
    int start = argc >= 4 ? std::stoi(argv[3]) : 0;
    int end = argc == 5 ? std::stoi(argv[4]) : 1000;
    int n, m, k;
    std::cin >> n >> m >> k;
    Rows choices;
    for (int i = 0; i < n; ++i) {
        int y;
        std::cin >> y;
        assert(y % period);
        choices[mod(y, 11)].push_back(y);
    }
    Lists rows = read(m, keep), columns = read(k, keep);
    assert(std::cin && rows.size()*columns.size() == (keep ? 105 : 324));
    Search search;
    Plan total{{},0};
    int id = 0;
    for (const auto& row : rows)
        for (const auto& column : columns) {
            int index = id++;
            if (index < start || index >= end) continue;
            Mask mask = shape(column);
            auto plan = choose_cut(choices, row, mask);
            total.visits += plan.visits;
            total.volume += plan.volume;
            total.joins += plan.joins;
            total.largest = std::max(plan.largest, total.largest);
            if (price) continue;
            search.run(choices, plan, mask);
            if ((index+1) % 20 == 0)
                std::cout << "Through " << index+1 << " visits " << search.visits
                          << " lifted " << search.lifted.size() << std::endl;
        }
    std::cout << "Joins, visits, volume, largest table " << total.joins << ' '
              << total.visits << ' ' << total.volume << ' ' << total.largest << '\n';
    if (price) return 0;
    auto& records = search.lifted;
    std::sort(records.begin(), records.end());
    assert(std::adjacent_find(records.begin(), records.end()) == records.end());
    std::ofstream output(argv[2]);
    for (const auto& record : records) {
        assert(record.size() == size_t(13-keep));
        for (int y : record) output << y << ' ';
        output << '\n';
    }
    output.close();
    assert(output);
    Values original;
    for (int i = -6; i <= 6; ++i) original.push_back(i*period);
    auto answers = complete(records, keep, sums(original));
    std::cout << "Cube and fourth, all lifts, exact " << search.hits << ' '
              << records.size() << ' ' << answers.size() << '\n';
    if (!records.empty()) {
        Values planted = records.front();
        if (keep) planted.insert(std::lower_bound(planted.begin(), planted.end(), 0), 0);
        auto check = complete(records, keep, sums(planted));
        assert(std::count(check.begin(), check.end(), planted) == 1);
        std::cout << "Changed-target solutions " << check.size() << '\n';
    }
}
