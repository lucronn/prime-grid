// Every three-product emission row with total multiplier mass <= 2615.
// Check all completions for simultaneous such rows and exact disjoint scores.
// clang++ -std=c++17 -O3 -Wall -Wextra
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <string_view>
#include <vector>

#ifdef NDEBUG
#error Keep the exact arithmetic checks enabled
#endif

namespace {
using I = std::int64_t;
using Vector = std::array<int, 6>;
using Scores = std::array<int, 5>;
constexpr Vector t{2105, 2102, 2097, 2090, 2084, 2081};
constexpr Scores sources{2070, 2067, 2049, 2015, 2010};
constexpr int cap = 2615;
constexpr I M = 1 << 18;
constexpr int bit(int i) { return 1 << i; }
int count(int bits) { return __builtin_popcount(unsigned(bits)); }
int mass(const Vector& v) { return std::accumulate(v.begin(), v.end(), 0); }
I residue(I x, I p) { return (x%p+p)%p; }

I reciprocal(I x, I p) {
    I value = 1;
    for (I e = p-2, a = x; e; e >>= 1, a = a*a%p)
        if (e & 1) value = value*a%p;
    assert(x*value%p == 1);
    return value;
}

struct Field {
    int f, h;
    I p, head;
    std::array<I, 6> w{}, inverse{};

    Field(int field, int pivot) : f(field), h(pivot), p(2*M*sources[f]+1) {
        // Multiply the original six coefficients by M and reduce directly.
        std::array<I,6> c{};
        for (int i = 0; i < 6; ++i) {
            c[i] = 1;
            for (int j = 0; j < 6; ++j)
                if (j != i) c[i] = c[i]*(2*M*t[j]+1)%p;
        }
        head = M*c[h]%p;
        for (int i = 0; i < 6; ++i) {
            if (i == h) continue;
            w[i] = residue(c[h]-c[i],p);
            inverse[i] = reciprocal(w[i],p);
        }
    }

    I mag(I x) const {
        x = residue(x,p);
        return std::min(x,p-x);
    }

    // Test every possible shifted entry against every possible ordinary
    // partner, solving for the latter by a single field division. Reversing
    // the partner sign is equivalent to taking its centered magnitude.
    void exclude_shifted_pairs() const {
        for (int i = 0; i < 6; ++i) {
            if (i == h) continue;
            for (int j = 0; j < 6; ++j) {
                if (j == i || j == h) continue;
                for (int a : {1,2}) for (int b : {1,2}) {
                    if (a == 2 && b == 2) continue;
                    I factor = b*reciprocal(a*w[j]%p,p)%p;
                    for (int x = 1; x <= cap-5; ++x) {
                        for (int sign : {-1,1}) {
                            I shifted = residue(x*w[i]+sign*head,p);
                            assert(shifted);
                            assert(mag(shifted*factor) + x + 4 > cap);
                        }
                    }
                }
            }
        }
    }

    // Ratios of unshifted entries lift to rational ratios: the cleared
    // difference has absolute value <= 2*24*95*cap, below the field prime.
    Vector ratio(int i, int j, int a = 1, int b = 1) const {
        int x = a*std::abs(t[j]-t[h])*(t[i]-sources[f]);
        int y = b*std::abs(t[i]-t[h])*(t[j]-sources[f]);
        int g = std::gcd(x,y);
        Vector v{};
        v[i] = x/g;
        v[j] = y/g;
        assert(mag(b*w[i]*v[i]) == mag(a*w[j]*v[j]));
        return v;
    }

    // A missing input contributes no disjoint edges. The baseline is thus
    // valid for every completion and exact away from the sparse pair events.
    int disjoint(const Vector& v) const {
        std::array<I,6> absolute{};
        int edges[10]{}, used = 0, best = 0;
        for (int i = 0; i < 6; ++i) {
            if (i == h || !v[i]) continue;
            I x = absolute[i] = mag(v[i]*w[i]);
            for (int j = 0; j < i; ++j) {
                I y = absolute[j];
                if (!y) continue;
                if (x == y || std::min(2*x,p-2*x) == y || std::min(2*y,p-2*y) == x)
                    edges[used++] = bit(i)|bit(j);
                if (x != y) continue;
                for (int k = 0; k < j; ++k)
                    if (absolute[k] == x) best = 2;
            }
        }
        for (int i = 0; i < used; ++i) {
            best = std::max(best,1);
            for (int j = 0; j < i; ++j)
                if (!(edges[i]&edges[j])) best = 2;
            I equal = 0;
            bool triple = true;
            for (int j = 0; j < 6; ++j) {
                if (j == h || (edges[i]&bit(j))) continue;
                if (!absolute[j] || (equal && equal != absolute[j])) triple = false;
                equal = absolute[j];
            }
            if (triple) return 3;
        }
        return best;
    }
};

struct Seed {
    // Zero at the pivot, five positive fixed coordinates elsewhere.
    Vector v;
    int plain = 0, overlap = 0, shifted = 0;

    int fields() const { return plain | overlap | shifted; }
    int pivot() const { return int(std::find(v.begin(),v.end(),0)-v.begin()); }
};

struct Census {
    std::vector<Seed> seeds;
    std::array<I,3> patterns{}, completions{};
    I pair_scales = 0;

    void record(Vector v, int f, int type) {
        int free = cap-mass(v);
        assert(free >= 1);
        ++patterns[type];
        completions[type] += free;
        Seed seed{v};
        if (type == 0) seed.plain = bit(f);
        if (type == 1) seed.overlap = bit(f);
        if (type == 2) seed.shifted = bit(f);
        seeds.push_back(seed);
    }

    // Three equal absolute weights, then two in one of the three ratios.
    void disjoint(const Field& field, int i, int j, int k, int l, int r) {
        Vector triple = field.ratio(i,j);
        auto second = field.ratio(i,k);
        int common = std::lcm(triple[i],second[i]);
        triple[j] *= common/triple[i];
        triple[k] = second[k]*(common/second[i]);
        triple[i] = common;
        assert(field.mag(triple[i]*field.w[i]) == field.mag(triple[k]*field.w[k]));
        for (int a : {1,2}) for (int b : {1,2}) {
            if (a == 2 && b == 2) continue;
            Vector pair = field.ratio(l,r,a,b);
            for (int x = 1; x*mass(triple)+mass(pair) < cap; ++x) {
                for (int y = 1; x*mass(triple)+y*mass(pair) < cap; ++y) {
                    Vector v{};
                    for (int u = 0; u < 6; ++u) v[u] = x*triple[u]+y*pair[u];
                    record(v,field.f,0);
                }
            }
        }
    }

    // Two triples intersect at r. The two other entries of either triple
    // have equal magnitude. Their weights determine the shared entry
    // modulo p, hence at most one possible positive scale at r.
    void overlap(const Field& field, int i, int j, int k, int l, int r) {
        Vector first = field.ratio(i,j), second = field.ratio(k,l);
        for (int x = 1; x*mass(first)+mass(second)+2 <= cap; ++x) {
            for (int y = 1; x*mass(first)+y*mass(second)+2 <= cap; ++y) {
                ++pair_scales;
                Vector v{};
                for (int u = 0; u < 6; ++u) v[u] = x*first[u]+y*second[u];
                const int budget = cap-1-mass(v);
                I a = field.w[i]*v[i]%field.p, b = field.w[k]*v[k]%field.p;
                for (int s : {-1,1}) for (int d : {-1,1}) for (int lead : {-1,0,1}) {
                    I value = residue(s*a+d*b+lead*field.head,field.p);
                    I scale = value*field.inverse[r]%field.p;
                    if (!scale || scale > budget) continue;
                    v[r] = int(scale);
                    assert((field.w[r]*v[r]-lead*field.head-s*a-d*b)%field.p == 0);
                    record(v,field.f,lead ? 2 : 1);
                }
            }
        }
    }

    void generate(const Field& field) {
        field.exclude_shifted_pairs();
        for (int i = 0; i < 6; ++i) for (int j = i+1; j < 6; ++j) {
            if (i == field.h || j == field.h) continue;
            int remaining[3]{}, n = 0;
            for (int k = 0; k < 6; ++k)
                if (k != field.h && k != i && k != j) remaining[n++] = k;
            disjoint(field,remaining[0],remaining[1],remaining[2],i,j);
            for (int r : remaining) {
                int k = -1, l = -1;
                for (int slot : remaining) {
                    if (slot == r) continue;
                    if (k < 0) k = slot;
                    else l = slot;
                }
                if (i < k) overlap(field,i,j,k,l,r);
            }
        }
    }

    void deduplicate() {
        std::sort(seeds.begin(),seeds.end(),[](const Seed& a,const Seed& b) { return a.v < b.v; });
        std::size_t n = 0;
        for (const auto& seed : seeds) {
            if (n && seeds[n-1].v == seed.v) {
                seeds[n-1].plain |= seed.plain;
                seeds[n-1].overlap |= seed.overlap;
                seeds[n-1].shifted |= seed.shifted;
            } else seeds[n++] = seed;
        }
        seeds.resize(n);
    }
};

struct Event {
    int value, field, pivot;
};

struct Joined {
    std::uint64_t key;
    int index;
    int missing;
    int partner;
};

// Each seed leaves one coordinate free. Join two different pivots on the
// four common fixed coordinates. The lower pivot owns that exact completion
// and the higher pivot suppresses it to avoid double counting.
struct Other {
    int value, fields;
    bool skip;
};

using Neighbors = std::vector<std::vector<Other>>;
Neighbors matches(const std::vector<Seed>& seeds) {
    std::vector<Joined> joins;
    joins.reserve(5*seeds.size());
    for (int i = 0; i < int(seeds.size()); ++i) {
        int h = seeds[i].pivot();
        for (int j = 0; j < 6; ++j) {
            if (j == h) continue;
            std::uint64_t key = bit(h)|bit(j);
            for (int k = 0; k < 6; ++k)
                if (k != h && k != j) key = (key << 12)+seeds[i].v[k];
            joins.push_back({key,i,h,seeds[i].v[j]});
        }
    }
    auto less = [](const Joined& a, const Joined& b) {
        return a.key != b.key ? a.key < b.key : a.missing < b.missing;
    };
    std::sort(joins.begin(),joins.end(),less);
    Neighbors result(seeds.size());
    for (std::size_t i = 0; i < joins.size();) {
        std::size_t middle = i, end = i;
        while (middle < joins.size() && joins[middle].key == joins[i].key &&
               joins[middle].missing == joins[i].missing) ++middle;
        while (end < joins.size() && joins[end].key == joins[i].key) ++end;
        for (std::size_t a = i; a < middle; ++a) {
            for (std::size_t b = middle; b < end; ++b) {
                const auto& u = joins[a];
                const auto& v = joins[b];
                if (mass(seeds[u.index].v)+v.partner > cap) continue;
                result[u.index].push_back({v.partner,seeds[v.index].fields(),false});
                result[v.index].push_back({u.partner,0,true});
            }
        }
        i = end;
    }
    return result;
}

struct Maximum {
    int score = -1;
    I ways = 0;
    Vector first{};

    void consider(int value, I n, const Vector& v) {
        if (value > score) {
            score = value;
            first = v;
            ways = 0;
        }
        if (value < score) return;
        ways += n;
        if (mass(v) < mass(first) || (mass(v) == mass(first) && v < first)) first = v;
    }

    void show(const char* label) const {
        std::cout << label << ' ' << score << " ways " << ways << " min sum " << mass(first);
        for (int x : first) std::cout << ' ' << x;
        std::cout << '\n';
    }
};

struct Pricing {
    std::vector<Field> fields;
    std::array<std::array<std::vector<std::vector<Event>>,6>,6> events;
    std::array<I,6> by_three{}, by_improvement{};
    Maximum disjoint, single, combined, two_rows, improved;
    I distinct = 0, inspected = 0;
    std::vector<Vector> panel;

    Pricing() {
        for (auto& slot : events) for (auto& list : slot) list.resize(cap+1);
        for (int f = 0; f < 5; ++f) for (int h = 0; h < 6; ++h) {
            fields.emplace_back(f,h);
            const auto& field = fields.back();
            for (int i = 0; i < 6; ++i) for (int j = 0; j < 6; ++j) {
                if (i == j || i == h || j == h) continue;
                for (int a : {1,2}) for (int b : {1,2}) {
                    if (a == 2 && b == 2) continue;
                    auto ratio = field.ratio(i,j,a,b);
                    for (int k = 1; k*mass(ratio)+4 <= cap; ++k)
                        events[i][j][k*ratio[j]].push_back({k*ratio[i],f,h});
                }
            }
        }
    }

    bool score(const Vector& v, const Scores& best, int mask, int copies) {
        int raw = std::accumulate(best.begin(),best.end(),0);
        int gain = 0, largest = 0;
        for (int f = 0; f < 5; ++f) {
            if (!(mask&bit(f))) continue;
            int extra = 3-best[f];
            // Even intersecting triples contain two disjoint equal pairs.
            assert(0 <= extra && extra <= 1);
            gain += extra;
            largest = std::max(largest,extra);
        }
        distinct += copies;
        by_three[count(mask)] += copies;
        by_improvement[gain] += copies;
        disjoint.consider(raw,copies,v);
        single.consider(raw+largest,copies,v);
        combined.consider(raw+gain,copies,v);
        if (count(mask) >= 2) two_rows.consider(raw+gain,copies,v);
        if (gain) improved.consider(raw+gain,copies,v);
        return gain && raw+gain >= 6;
    }

    struct Completion {
        Scores scores{};
        int mask = 0;
        bool skip = false;
    };
    std::array<Completion, cap+1> cases{};

    void evaluate(const Seed& seed, const std::vector<Other>& other) {
        int h = seed.pivot();
        int budget = cap-mass(seed.v);
        Vector v = seed.v;
        Scores baseline{};
        for (const auto& field : fields)
            baseline[field.f] = std::max(baseline[field.f],field.disjoint(v));

        // Away from a pair involving h or a new three-term row, all scores
        // stay at baseline. The first event initializes that completion.
        std::vector<int> touched;
        auto event = [&](int x) -> Completion& {
            Completion& c = cases[x];
            if (!c.mask) {
                c.mask = seed.fields();
                c.scores = baseline;
                touched.push_back(x);
            }
            return c;
        };
        for (const auto& item : other) {
            auto& c = event(item.value);
            c.mask |= item.fields;
            c.skip |= item.skip;
        }
        for (int j = 0; j < 6; ++j) {
            if (j == h) continue;
            for (auto e : events[h][j][seed.v[j]]) {
                if (e.value > budget) continue;
                auto& c = event(e.value);
                v[h] = e.value;
                c.scores[e.field] = std::max(c.scores[e.field],fields[6*e.field+e.pivot].disjoint(v));
            }
        }
        int untouched = budget-int(touched.size());
        if (untouched) {
            v[h] = 1;
            while (cases[v[h]].mask) ++v[h];
            if (score(v,baseline,seed.fields(),untouched)) {
                for (int x = 1; x <= budget; ++x) {
                    if (cases[x].mask) continue;
                    v[h] = x;
                    panel.push_back(v);
                }
            }
        }
        for (int x : touched) {
            auto& c = cases[x];
            v[h] = x;
            if (!c.skip && score(v,c.scores,c.mask,1)) panel.push_back(v);
            c = {};
        }
        inspected += touched.size();
    }

    void report() const {
        std::cout << "Distinct settings, sparse events " << distinct << ' ' << inspected;
        std::cout << "\nBy destinations admitting three products";
        for (I x : by_three) std::cout << ' ' << x;
        std::cout << "\nBy additional savings over disjoint";
        for (I x : by_improvement) std::cout << ' ' << x;
        std::cout << '\n';
        disjoint.show("Disjoint within this set");
        single.show("One unrestricted three-term row");
        combined.show("All available three-term rows");
        if (two_rows.ways) two_rows.show("At least two three-term rows");
        if (improved.ways) improved.show("Strictly better than disjoint");
    }
};

// A direct control that does not assume the classification by supports.
// Enumerate the signed box words and test all 11 head choices by removing
// one pivot from each two-word span. Only small witnesses use this path.
int direct_three(const Pricing& pricing, const Vector& v) {
    int fields = 0;
    for (const Field& field : pricing.fields) {
        std::vector<Vector> words;
        for (int code = 0; code < 3125; ++code) {
            Vector word{};
            int index = code, weight = 0, g = 0;
            for (int i = 0; i < 6; ++i) {
                if (i == field.h) continue;
                word[i] = index%5-2;
                index /= 5;
                g = std::gcd(g,word[i]);
                weight += std::abs(word[i]);
            }
            if (word > Vector{} && weight <= 3 && g == 1) words.push_back(word);
        }
        assert(words.size() == 105);
        for (int head = -6; head <= 6; ++head) {
            if (std::abs(head) == field.h+1) continue;
            std::array<I,6> target{};
            for (int i = 0; i < 6; ++i) target[i] = field.w[i]*v[i]%field.p;
            if (head) target[std::abs(head)-1] -= head > 0 ? field.head : -field.head;
            for (std::size_t a = 0; a < words.size(); ++a) {
                const auto& x = words[a];
                int i = 0;
                while (!x[i]) ++i;
                for (std::size_t b = 0; b < a; ++b) {
                    const auto& y = words[b];
                    int j = 0;
                    while (x[i]*y[j] == x[j]*y[i]) ++j;
                    I det = x[i]*y[j]-x[j]*y[i];
                    I first = y[j]*target[i]-y[i]*target[j];
                    I second = x[i]*target[j]-x[j]*target[i];
                    int k = 0;
                    while (k < 6 && (det*target[k]-first*x[k]-second*y[k])%field.p == 0) ++k;
                    if (k == 6) fields |= bit(field.f);
                }
            }
        }
    }
    return fields;
}
} // namespace

int main(int argc, char** argv) {
    const bool seeds = argc == 2 && std::string_view(argv[1]) == "--seeds";
    const bool tuples = seeds || (argc == 2 && std::string_view(argv[1]) == "--tuples");
    if (argc != 1 && !tuples) return 2;
    assert(2*24*95*cap < 2*M*sources.back()+1);
    Census census;
    Pricing pricing;
    for (const auto& field : pricing.fields) census.generate(field);
    if (!tuples) {
        for (int i = 0; i < 3; ++i)
            std::cout << "Type, fixed patterns, completions " << i << ' ' << census.patterns[i]
                      << ' ' << census.completions[i] << '\n';
        std::cout << "Pair scales " << census.pair_scales << '\n';
    }
    census.deduplicate();
    if (seeds) {
        assert(census.seeds.size()==174462 && !census.patterns[2]);
        for (const auto& seed : census.seeds) {
            for (int x : seed.v) std::cout << x << ' ';
            std::cout << seed.fields() << '\n';
        }
        return 0;
    }
    if (!tuples) std::cout << "Distinct fixed rows " << census.seeds.size() << '\n';
    auto neighbors = matches(census.seeds);
    for (std::size_t i = 0; i < census.seeds.size(); ++i)
        pricing.evaluate(census.seeds[i],neighbors[i]);
    if (!tuples) pricing.report();
    assert(census.patterns[2] == 0);
    assert(pricing.distinct == 141267700 && pricing.by_three[1]+1 == pricing.distinct);
    assert(pricing.by_three[2] == 1 && pricing.combined.score == 7);
    assert((pricing.two_rows.first == Vector{836,816,324,230,51,44}));
    assert(direct_three(pricing,pricing.two_rows.first) == (bit(0)|bit(1)));
    assert(direct_three(pricing,{835,816,324,230,51,44}) == bit(0));
    assert(direct_three(pricing,{836,816,324,229,51,44}) == 0);
    auto& panel = pricing.panel;
    std::sort(panel.begin(),panel.end());
    assert(panel.size() == 2887 && std::adjacent_find(panel.begin(),panel.end()) == panel.end());
    if (tuples) {
        for (const Vector& v : panel) {
            for (int i = 0; i < 6; ++i) std::cout << (i ? " " : "") << v[i];
            std::cout << '\n';
        }
    }
}
