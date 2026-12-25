// Search all disjoint groups under the weighted Pell level guard.
// Use clang++ -std=c++17 -O3 with assertions enabled.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <map>
#include <string_view>
#include <tuple>
#include <vector>
#ifdef NDEBUG
#error Keep assertions enabled
#endif

namespace {
constexpr int limit = 2615;
constexpr std::array<int, 5> fields{2070,2067,2049,2015,2010};
constexpr std::array<int, 6> t{2105,2102,2097,2090,2084,2081};
constexpr int bit(int i) { return 1 << i; }
int first(int mask) { return __builtin_ctz(unsigned(mask)); }
using Vector = std::array<std::uint16_t, 6>;

struct Link {
    int i, j, num, den;
};

struct State {
    // Each component shares a positive integer scale. Its entries
    // have gcd one, so their sum is an exact lower bound.
    Vector value{1,1,1,1,1,1};
    std::array<std::uint8_t, 6> block{1,2,4,8,16,32};
    int sum = 6;
    int pieces = 6;

    bool operator<(const State& s) const {
        return std::tie(block,value)<std::tie(s.block,s.value);
    }
    bool operator==(const State& s) const {
        return block == s.block && value == s.value;
    }
    // A failed join discards this branch. The two required multipliers
    // are forced up to a common positive multiple by value[i]/value[j].
    bool join(Link edge) {
        auto [i,j,a,b] = edge;
        const int x = a*value[j], y = b*value[i];
        const int left = block[i], right = block[j];
        if (left == right) return x == y;
        const int g = std::gcd(x,y);
        const int m = x/g, n = y/g;
        if (m+n > limit) return false;
        for (int mask = left | right; mask; mask &= mask-1) {
            const int k = first(mask);
            const int scale = block[k] == left ? m : n;
            sum += (scale-1)*value[k];
            if (sum > limit) return false;
            value[k] *= scale;
            block[k] = left | right;
        }
        --pieces;
        return true;
    }
};

using States = std::vector<State>;
template<typename T>
void dedup(std::vector<T>& items) {
    std::sort(items.begin(),items.end());
    items.erase(std::unique(items.begin(),items.end()),items.end());
}

struct Pattern {
    int mask;
    Link one;
    Link two{};
};

struct Catalog {
    std::array<std::vector<std::array<Link,2>>,5> doubles;
    std::vector<Link> links;
    States seeds;
    explicit Catalog(std::map<State,int>* paired=nullptr) {
        for (int f = 0; f < 5; ++f) {
            for (int h = 0; h < 6; ++h) groups(f,h);
            assert(doubles[f].size() == 870);
        }
        // A total of at least seven needs either one three-saving
        // row (seeded inside groups) or two rows saving two each.
        for (int f = 0; f < 5; ++f) {
            for (int k = 0; k < f; ++k) {
                for (const auto& a : doubles[f]) {
                    State base;
                    if (!base.join(a[0]) || !base.join(a[1])) continue;
                    for (const auto& b : doubles[k]) {
                        State test = base;
                        if (!test.join(b[0]) || !test.join(b[1])) continue;
                        seeds.push_back(test);
                        if (paired) paired->try_emplace(test,bit(k)|bit(f));
                    }
                }
            }
        }
        assert(links.size() == 900);
        dedup(seeds);
        assert(seeds.size() == 124846);
    }

    void groups(int f, int h) {
        auto link = [=](int i, int j, int a=1, int b=1) {
            const int num = a*std::abs(t[j]-t[h])*(t[i]-fields[f]);
            const int den = b*std::abs(t[i]-t[h])*(t[j]-fields[f]);
            const int d = std::gcd(num,den);
            return Link{i,j,num/d,den/d};
        };
        std::vector<Pattern> pairs, triples;
        for (int i = 0; i < 6; ++i) {
            if (h == i) continue;
            for (int j = i+1; j < 6; ++j) {
                if (h == j) continue;
                const int mask = bit(i) | bit(j);
                for (auto edge : {link(i,j),link(i,j,2,1),link(i,j,1,2)}) {
                    links.push_back(edge);
                    pairs.push_back({mask,edge,{}});
                }
                for (int k = j+1; k < 6; ++k) {
                    if (k == h) continue;
                    triples.push_back({mask | bit(k),link(i,j),link(i,k)});
                }
            }
        }
        for (const auto& a : pairs)
            for (const auto& b : pairs)
                if (a.mask < b.mask && !(a.mask & b.mask)) doubles[f].push_back({a.one,b.one});
        for (const auto& a : triples) {
            doubles[f].push_back({a.one,a.two});
            for (const auto& b : pairs) {
                if (a.mask & b.mask) continue;
                State s;
                if (s.join(a.one) && s.join(a.two) && s.join(b.one)) seeds.push_back(s);
            }
        }
    }
};

// Solve each 5-tail disjoint row directly, using equality of magnitudes
// after cross multiplication. A legal partition contains at most two groups.
int row(const Vector& v, int field, int h) {
    std::array<int,6> num{}, den{}, equal{}, edges{};
    int vertices = 0;
    for (int i = 0; i < 6; ++i) {
        if (i == h) continue;
        num[i] = v[i]*std::abs(t[i]-t[h]);
        den[i] = t[i]-field;
        for (int j = 0; j < i; ++j) {
            if (j == h) continue;
            int x = num[i]*den[j], y = num[j]*den[i];
            if (x != y && 2*x != y && x != 2*y) continue;
            if (x == y) {
                equal[i] |= bit(j);
                equal[j] |= bit(i);
            }
            edges[i] |= bit(j);
            edges[j] |= bit(i);
            vertices |= bit(i) | bit(j);
        }
    }
    if (!vertices) return 0;
    int best = 1;
    for (int i = 0; i < 6; ++i) {
        if (__builtin_popcount(unsigned(equal[i])) >= 2) best = 2;
        for (int js = edges[i] & (bit(i)-1); js; js &= js-1) {
            const int rest = 63 ^ bit(h) ^ bit(i) ^ bit(first(js));
            int k = first(rest);
            if ((equal[k] & rest) == (rest ^ bit(k))) return 3;
            for (int m = rest; m && best < 2; m &= m-1)
                if (edges[first(m)] & rest) best = 2;
        }
    }
    return best;
}
int score(const Vector& v) {
    int total = 0;
    for (int field : fields) {
        int best = 0;
        for (int h = 0; h < 6; ++h) best = std::max(best, row(v,field,h));
        total += best;
    }
    return total;
}

void print(const Vector& v) {
    for (int i = 0; i < 6; ++i) std::cout << (i ? " " : "") << v[i];
    std::cout << '\n';
}

std::vector<Vector> census(const Catalog& catalog, bool verbose) {
    // Every additional pair either already holds inside a block, or
    // fixes a ratio between two blocks. Include partially joined states
    // to cover assignments with disconnected optimal groupings.
    std::array<States,4> tier;
    for (const auto& s : catalog.seeds) {
        assert(s.pieces == 2 || s.pieces == 3);
        tier[s.pieces].push_back(s);
    }
    std::vector<Vector> connected;
    std::int64_t joins = 0;
    for (int count : {3,2}) {
        auto& items = tier[count];
        dedup(items);
        assert(items.size() == (count == 3 ? 851 : 203598));
        int best = 0;
        for (const State& s : items) {
            best = std::max(best,score(s.value));
            for (Link link : catalog.links) {
                if (s.block[link.i] == s.block[link.j]) continue;
                ++joins;
                State next = s;
                if (!next.join(link)) continue;
                if (count == 2) connected.push_back(next.value);
                else tier[2].push_back(next);
            }
        }
        if (verbose) std::cout << "Components, states, best " << count << ' '
                               << items.size() << ' ' << best << '\n';
        assert(best == (count == 3 ? 5 : 6));
    }
    assert(joins == 101368140 && connected.size() == 2323322);
    dedup(connected);
    assert(connected.size() == 1013764);
    std::array<int,16> hist{};
    std::vector<Vector> winners;
    for (const Vector& v : connected) {
        const int cuts = score(v);
        ++hist[cuts];
        if (cuts >= 7) winners.push_back(v);
    }
    if (verbose) {
        std::cout << "Links attempted, connected states " << joins << ' ' << connected.size()
                  << "\nConnected histogram from zero";
        for (int n : hist) std::cout << ' ' << n;
        std::cout << '\n';
    }
    assert((hist == decltype(hist){0,0,0,136395,676417,186734,14067,151}));
    return winners;
}

int sum(const Vector& v) {
    return std::accumulate(v.begin(),v.end(),0);
}

} // namespace

int main(int argc, char** argv) {
    if (argc==2 && std::string_view(argv[1])=="--pairs") {
        // The recorded two destinations work at every positive
        // multiple of each component. One such pair per state suffices.
        std::map<State,int> paired;
        const Catalog catalog(&paired);
        assert(paired.size()==124178);
        for (const auto& [s,mask] : paired) {
            for (int x : s.value) std::cout << x << ' ';
            for (int x : s.block) std::cout << x << ' ';
            std::cout << mask << '\n';
        }
        return 0;
    }
    const bool tuples = argc == 2 && std::string_view(argv[1]) == "--tuples";
    if (argc != 1 && !tuples) return 2;
    assert(score({19,16,9,2,1,1}) == 6);
    assert(score({18,16,9,2,1,1}) == 4);
    const Catalog catalog;
    auto winners = census(catalog,!tuples);
    std::sort(winners.begin(),winners.end(),[](const Vector& a, const Vector& b) {
        if (sum(a) != sum(b)) return sum(a) < sum(b);
        return a < b;
    });
    assert(winners.size() == 151);
    assert((winners.front() == Vector{20,115,198,40,55,44}));
    assert(sum(winners[1]) > 472);
    if (tuples) {
        for (const auto& v : winners) print(v);
        return 0;
    }
    std::cout << "Smallest sum " << sum(winners.front()) << ", scales ";
    print(winners.front());
    for (int cap : {2615,2286,2097}) {
        int primitive = 0, all = 0;
        for (const auto& v : winners) {
            primitive += sum(v) <= cap;
            all += cap/sum(v);
        }
        std::cout << "Sum cap, primitive, including multiples " << cap << ' '
                  << primitive << ' ' << all << '\n';
    }
}
