// Exhaust 17^6 output multipliers for five modular rows. Rebuild
// with -DSCALE_LIMIT=19 to check the enlarged coordinate system.
// Count exact disjoint products and bound the cost with overlapping forms.
// Compile with assertions enabled, clang++ -O3 -std=c++17.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <iostream>
#include <numeric>
#include <unordered_map>
#include <vector>

#ifdef NDEBUG
#error Keep all checks enabled
#endif

namespace {
using I = std::int64_t;
using U = unsigned;
using Mask = std::uint16_t;
using Row = std::array<int, 5>;
constexpr I M = 1 << 18;
constexpr Row input{2070, 2067, 2049, 2015, 2010};
constexpr std::array<int, 6> fixed{2105, 2102, 2097, 2090, 2084, 2081};
#ifndef SCALE_LIMIT
#define SCALE_LIMIT 17
#endif
constexpr int limit = SCALE_LIMIT;
static_assert(limit == 17 || limit == 19);
constexpr int size4 = limit*limit*limit*limit;
constexpr int size5 = size4*limit;
constexpr int all_heads = (1 << 11)-1;
constexpr int bit(int i) { return 1 << i; }
constexpr int pop(int mask) { return __builtin_popcount(U(mask)); }
constexpr int exponent(int n) { return n ? limit*exponent(n-1) : 1; }

I residue(I x, I q) { return (x%q+q)%q; }

I inverse(I x, I p) {
    I a = residue(x, p), result = 1;
    for (I e = p-2; e; e >>= 1, a = a*a%p) {
        if (e & 1) result = result*a%p;
    }
    assert(residue(result*x, p) == 1);
    return result;
}

Row unpack(int code) {
    Row values{};
    for (int& v : values) {
        v = code%limit+1;
        code /= limit;
    }
    return values;
}

int subcode(const Row& values, int mask) {
    int index = 0;
    for (int i = 4; i >= 0; --i) {
        if (mask & bit(i)) index = limit*index+values[i]-1;
    }
    return index;
}

// Tails of admissible forms have absolute sum at most three. Every
// primitive tail of that size fits. Signs are independent, so store
// positive normal magnitudes only, in base nine.
struct Relations {
    std::array<std::array<bool, 6561>, 5> valid{};
    std::array<std::vector<int>, 8*limit+1> divisors;
    std::vector<int> products;

    Relations() {
        for (int n = 2; n <= 4; ++n) enumerate(n);
        for (int a = 1; a <= 8; ++a)
            for (int v = 1; v <= limit; ++v) divisors[a*v].push_back(a);
        for (int i = 1; i <= 8*limit; ++i) {
            if (divisors[i].empty()) continue;
            products.push_back(i);
            products.push_back(-i);
        }
    }

    void enumerate(int n) {
        std::vector<Row> words;
        for (int code = 0; code < 625; ++code) {
            int t = code, mass = 0, common = 0;
            Row v{};
            for (int i = 0; i < n; ++i) {
                v[i] = t%5-2;
                t /= 5;
                mass += std::abs(v[i]);
                common = std::gcd(common, v[i]);
            }
            if (!t && mass <= 3 && common == 1 && v > Row{}) words.push_back(v);
        }
        std::array<Row, 3> basis{};
        auto visit = [&](auto&& self, int depth, size_t start) -> void {
            if (depth < n-1) {
                for (size_t i = start; i < words.size(); ++i) {
                    basis[depth] = words[i];
                    self(self, depth+1, i+1);
                }
                return;
            }
            Row normal{};
            int common = 0;
            for (int i = 0; i < n; ++i) {
                int a = (i+1)%n, b = (i+2)%n, c = (i+3)%n;
                const auto& [x, y, z] = basis;
                int v = x[a];
                if (n == 3) v = x[a]*y[b]-x[b]*y[a];
                if (n == 4) v = x[a]*(y[b]*z[c]-y[c]*z[b])
                               +x[b]*(y[c]*z[a]-y[a]*z[c])
                               +x[c]*(y[a]*z[b]-y[b]*z[a]);
                if (!v) return; // smaller supports have their own table
                normal[i] = std::abs(v);
                common = std::gcd(common, v);
            }
            int index = 0;
            for (int i = 0; i < n; ++i) {
                const int h = normal[i]/common;
                assert(1 <= h && h <= 8);
                index = index*9+h;
            }
            valid[n][index] = true;
        };
        visit(visit, 0, 0);
        constexpr int expected[] = {0, 0, 3, 19, 255};
        const auto count = std::count(valid[n].begin(), valid[n].end(), true);
        assert(count == expected[n]);
        std::cout << "Support, unsigned primitive normals " << n << ' ' << count << '\n';
    }
};

struct Table {
    const Relations& relations;
    I p;
    Row b{};
    // Bit 0 means the head is L alone. Bits 2i+1 and 2i+2 encode L ± v_i.
    std::array<std::vector<Mask>, 32> flags;
    std::array<std::array<I, limit+1>, 5> magnitudes{};

    Table(const Relations& r, int source, int pivot) : relations(r), p(2*M*source+1) {
        int n = 0;
        for (int t : fixed) {
            if (t == pivot) continue;
            b[n] = int(residue((t-pivot)*inverse(t-source,p),p));
            for (int x = 1; x <= limit; ++x) {
                I w = x*I(b[n])%p;
                assert(w && w != M && w != p-M);
                magnitudes[n][x] = std::min(w,p-w);
            }
            ++n;
        }
        for (int mask = 1; mask < 31; ++mask) {
            if (pop(mask) < 2) continue;
            flags[mask].resize(exponent(pop(mask)));
            fill(mask);
            // A relation on a smaller support applies for every missing value.
            if (pop(mask) > 2) {
                for (int i = 0; i < 5; ++i) {
                    if (!(mask & bit(i))) continue;
                    const int stride = exponent(pop(mask & (bit(i)-1)));
                    const auto& sub = flags[mask^bit(i)];
                    for (int j = 0; j < int(sub.size()); ++j) {
                        if (!sub[j]) continue;
                        const int base = (j/stride)*stride*limit+j%stride;
                        for (int v = 0; v < limit; ++v) flags[mask][base+stride*v] |= sub[j];
                    }
                }
            }
        }
    }

    void fill(int mask) {
        Row positions{};
        int n = 0, absent = all_heads;
        for (int i = 0; i < 5; ++i) {
            if (mask & bit(i)) {
                positions[n++] = i;
                absent &= ~(3 << (2*i+1));
            }
        }
        // Enumerate h_i*lambda_i, matching the two partial sums before
        // factoring them back into a primitive normal and a legal scale.
        std::unordered_multimap<int, std::pair<int,int>> sums;
        const auto& products = relations.products;
        sums.reserve(products.size()*products.size()/2);
        for (int x : products) {
            if (x < 0) continue;
            for (int y : products) {
                const int key = int(residue(I(x)*b[positions[0]]+I(y)*b[positions[1]],p));
                sums.emplace(key, std::pair{x,y});
            }
        }
        Row u{};
        auto recover = [&](auto&& self, int i, int code, int normal, int delta, int heads) -> void {
            if (i == n) {
                if (relations.valid[n][normal]) flags[mask][code] |= heads;
                return;
            }
            const int sign = u[i] < 0 ? -1 : 1;
            for (int h : relations.divisors[std::abs(u[i])]) {
                const int value = std::abs(u[i])/h;
                int options = heads;
                if (std::abs(delta) == h)
                    options |= bit(2*positions[i]+(delta == sign*h ? 1 : 2));
                self(self, i+1, code+(value-1)*exponent(i), normal*9+h, delta, options);
            }
        };
        const std::vector<int> zero{0};
        for (int z : (n >= 3 ? products : zero)) {
            for (int w : (n >= 4 ? products : zero)) {
                const I sum = I(z)*b[positions[2]]+I(w)*b[positions[3]];
                for (int delta = -8; delta <= 8; ++delta) {
                    auto [it, end] = sums.equal_range(int(residue(M*delta-sum,p)));
                    for (; it != end; ++it) {
                        u = {it->second.first, it->second.second, z, w, 0};
                        recover(recover, 0, 0, 0, delta, delta == 0 ? absent : 0);
                    }
                }
            }
        }
    }

    // With at most three prepared forms a five-product expression
    // must contain a single tail unit. Delete that coordinate.
    bool small_normal(const Row& values) const {
        for (int i = 0; i < 5; ++i) {
            const int mask = 31^bit(i);
            if (flags[mask][subcode(values,mask)]) return true;
        }
        return false;
    }

    // Test all projections that are too large to be independent.
    // The same choice of leading form must work on every projection.
    int bound(const Row& values) const {
        int heads = all_heads;
        for (int i = 0; i < 5; ++i) {
            const int mask = 31^bit(i);
            heads &= flags[mask][subcode(values,mask)];
            if (!heads) return 1;
        }
        for (int i = 0; i < 5; ++i) {
            for (int j = 0; j < i; ++j) {
                const int mask = 31^bit(i)^bit(j);
                heads &= flags[mask][subcode(values,mask)];
                if (!heads) return 2;
            }
        }
        return 3;
    }

    // An edge groups a pair with absolute weights 1:1, 1:2 or 2:1.
    // A triple requires equal magnitudes, and no group can be larger.
    int disjoint(const Row& values) const {
        Row edges{}, equal{};
        int vertices = 0;
        for (int i = 0; i < 5; ++i) {
            I x = magnitudes[i][values[i]];
            I twice = std::min(2*x,p-2*x);
            for (int j = 0; j < i; ++j) {
                I y = magnitudes[j][values[j]];
                if (x == y) {
                    equal[i] |= bit(j);
                    equal[j] |= bit(i);
                }
                if (x == y || twice == y || x == std::min(2*y,p-2*y)) {
                    edges[i] |= bit(j);
                    edges[j] |= bit(i);
                    vertices |= bit(i) | bit(j);
                }
            }
        }
        if (!vertices) return 0;
        int best = 1;
        for (int i = 0; i < 5; ++i) {
            for (int j = 0; j < i; ++j) {
                if (!(edges[i] & bit(j))) continue;
                const int rest = 31^bit(i)^bit(j);
                const int k = __builtin_ctz(U(rest));
                if ((equal[k] & rest) == (rest^bit(k))) return 3;
                for (int h = 0; h < 5; ++h)
                    if ((rest & bit(h)) && (edges[h] & rest)) best = 2;
            }
            if (pop(equal[i]) >= 2) best = 2;
        }
        return best;
    }
};

I dot(const Row& a, const Row& b) {
    return std::inner_product(a.begin(), a.end(), b.begin(), I(0),
                             std::plus<I>{}, std::multiplies<I>{});
}

// Recover all short normals on at most four of the five coordinates.
// Two independent annihilators with three independent short common
// solutions give a basis and a rank certificate over every large field.
struct Exact {
    std::vector<Row> normals, words;

    explicit Exact(const Relations& relations) {
        for (int mask = 1; mask < 31; ++mask) {
            const int n = pop(mask);
            if (n < 2) continue;
            for (int code = 1; code < 6561; ++code) {
                if (!relations.valid[n][code]) continue;
                for (int signs = 0; signs < bit(n-1); ++signs) {
                    Row h{};
                    int k = 0, digits = code;
                    for (int i = 4; i >= 0; --i) {
                        if (!(mask & bit(i))) continue;
                        h[i] = (signs & bit(k) ? -1 : 1)*(digits%9);
                        ++k;
                        digits /= 9;
                    }
                    normals.push_back(h);
                }
            }
        }
        for (int code = 0; code < 3125; ++code) {
            Row word{};
            int mass = 0, t = code, common = 0;
            for (int& x : word) {
                x = t%5-2;
                t /= 5;
                mass += std::abs(x);
                common = std::gcd(common,x);
            }
            if (mass <= 3 && common == 1 && word > Row{}) words.push_back(word);
        }
        assert(words.size() == 105 && normals.size() == 11020);
    }

    bool spans(const Row& h, const Row& k) const {
        Row a{}, b{};
        int i = -1, j = -1;
        for (const Row& x : words) {
            if (dot(x,h) || dot(x,k)) continue;
            if (i < 0) {
                a = x;
                i = 0;
                while (!a[i]) ++i;
            } else if (j < 0) {
                b = x;
                j = 0;
                while (b[j]*a[i] == b[i]*a[j]) ++j;
            } else {
                for (int l = 0; l < 5; ++l) {
                    if (x[l]*(a[i]*b[j]-b[i]*a[j]) + x[i]*(a[j]*b[l]-b[j]*a[l])
                        + x[j]*(a[l]*b[i]-b[l]*a[i])) return true;
                }
            }
        }
        return false;
    }

    bool four(const Table& table, const Row& values) const {
        Row target{};
        const I inv = inverse(M,table.p);
        for (int i = 0; i < 5; ++i)
            target[i] = int((I(table.b[i])*values[i]%table.p)*inv%table.p);
        std::vector<std::pair<Row,int>> matches;
        for (const Row& h : normals) {
            I delta = residue(dot(h,target),table.p);
            if (delta > table.p/2) delta -= table.p;
            if (std::abs(delta) > 8) continue;
            int heads = delta == 0;
            for (int i = 0; i < 5; ++i) {
                if (h[i] == delta) heads |= bit(2*i+1);
                if (-h[i] == delta) heads |= bit(2*i+2);
            }
            if (!heads) continue;
            for (const auto& [other, options] : matches)
                if ((heads & options) && spans(h,other)) return true;
            matches.emplace_back(h,heads);
        }
        return false;
    }
};

using Counts = std::array<int, 6>;

template<size_t N>
void show(const char* label, const std::array<int,N>& values) {
    std::cout << label;
    for (int v : values) std::cout << ' ' << v;
    std::cout << '\n';
}

struct Scores {
    int disjoint = 0;
    int limited = 0;
    int unrestricted = 0;

    void consider(int entry) {
        disjoint = std::max(disjoint, entry%4);
        limited = std::max(limited, entry/4);
        unrestricted = std::max(1, limited);
    }

    void add(const Scores& row) {
        disjoint += row.disjoint;
        limited += row.limited;
        unrestricted += row.unrestricted;
    }
};

} // namespace

int main() {
    Relations relations;
    Exact census(relations);
    std::array<std::array<std::vector<std::uint8_t>, 5>, 6> data;
    Counts common{}, common_limited{}, common_unrestricted{};
    int projected_count = 0, four_count = 0;
    for (int h = 0; h < 6; ++h) {
        for (int f = 0; f < 5; ++f) {
            Table table(relations, input[f], fixed[h]);
            auto& entries = data[h][f];
            entries.reserve(size5);
            int preliminary = 0, four = 0;
            for (int index = 0; index < size5; ++index) {
                const Row values = unpack(index);
                int bound = table.bound(values);
                assert(bound <= 2);
                if (bound == 2) {
                    ++preliminary;
                    if (census.four(table, values)) ++four;
                    else bound = 1;
                }
                if (bound == 1 && !table.small_normal(values)) bound = 0;
                const int exact = table.disjoint(values);
                assert(bound >= exact);
                // Lower two bits hold the exact disjoint saving. Upper bits
                // bound the saving with at most three prepared forms.
                entries.push_back(std::uint8_t(bound*4+exact));
            }
            if (preliminary)
                std::cout << "Pivot, field, preliminary, exact four " << h << ' ' << f
                          << ' ' << preliminary << ' ' << four << '\n';
            projected_count += preliminary;
            four_count += four;
        }
        for (int index = 0; index < size5; ++index) {
            Scores total;
            for (int f = 0; f < 5; ++f) {
                Scores row;
                row.consider(data[h][f][index]);
                total.add(row);
            }
            common[h] = std::max(common[h], total.disjoint);
            common_limited[h] = std::max(common_limited[h], total.limited);
            common_unrestricted[h] = std::max(common_unrestricted[h], total.unrestricted);
        }
    }
    const bool original = limit == 17;
    assert(projected_count == (original ? 11391 : 18200));
    assert(four_count == (original ? 2584 : 4034));
    show("Common pivot, disjoint", common);
    show("Common pivot, at most three preparations (bound)", common_limited);
    show("Common pivot, unrestricted (bound)", common_unrestricted);
    if (original) {
        assert((common == Counts{4,2,2,3,3,2}));
        assert((common_limited == Counts{4,3,3,4,4,4}));
        assert((common_unrestricted == Counts{6,5,5,6,6,5}));
    } else {
        assert((common == Counts{4,3,2,3,3,2}));
        assert((common_limited == Counts{4,5,3,4,4,4}));
        assert((common_unrestricted == Counts{6,6,5,6,6,5}));
    }

    using Histogram = std::array<int, 11>;
    Histogram hist{}, limited{}, unrestricted{}, through18{};
    std::array<int, 7> by_changes{};
    for (int code = 0; code < size5*limit; ++code) {
        // Each pivot drops its own digit of the shared base-17 index.
        std::array<Scores,5> rows{};
        int changed = 0, stride = 1, maximum = 0;
        for (int h = 0; h < 6; ++h) {
            const int index = code%stride+(code/stride/limit)*stride;
            maximum = std::max(maximum, 1+code/stride%limit);
            changed += (code/stride)%limit != 0;
            stride *= limit;
            for (int f = 0; f < 5; ++f) rows[f].consider(data[h][f][index]);
        }
        Scores total;
        for (const auto& row : rows) total.add(row);
        if (total.disjoint == (original ? 5 : 6) || total.unrestricted >= 7 || total.limited == 6) {
            int key = code;
            Counts scales{};
            for (int& value : scales) {
                value = key%limit+1;
                key /= limit;
            }
            if (total.disjoint == (original ? 5 : 6)) show("Best disjoint scales", scales);
            if (total.unrestricted >= 7) {
                assert((scales == Counts{19,16,9,2,1,1} || scales == Counts{19,16,9,2,17,11}));
                assert(rows[3].unrestricted == 1);
                show("Seven-saving upper bound", scales);
            }
            if (total.limited == 6) {
                assert((scales == Counts{19,16,9,2,1,1}));
                const Row required{2,2,1,0,1};
                for (int f = 0; f < 5; ++f) assert(rows[f].limited == required[f]);
                show("Six-saving upper bound with three preparations", scales);
            }
        }
        if (maximum <= 18) ++through18[total.disjoint];
        ++hist[total.disjoint];
        ++limited[total.limited];
        ++unrestricted[total.unrestricted];
        by_changes[changed] = std::max(by_changes[changed], total.disjoint);
    }
    show("Disjoint maximum by exact nonunit count", by_changes);
    show("Independent pivots, disjoint histogram", hist);
    show("Independent pivots, at most three preparations (bound)", limited);
    show("Independent pivots, unrestricted (bound)", unrestricted);
    if (original) {
        assert((hist == Histogram{11797275,10000826,2075075,261206,3177,10}));
        assert((limited == Histogram{8061782,11992631,3508997,566111,7974,74}));
        assert((unrestricted == Histogram{0,0,0,0,0,24093896,43673}));
    } else {
        show("Disjoint histogram through 18", through18);
        assert((through18 == Histogram{16954294,13612711,2996092,441813,7254,60}));
        assert((hist == Histogram{24380269,18208865,3889520,554753,12136,337,1}));
        assert((limited == Histogram{16749954,22050137,6854458,1346803,43646,882,1}));
        assert((unrestricted == Histogram{0,0,0,0,0,46969560,76319,2}));
    }
}
