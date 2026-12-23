// Short projections for two staged inverse outputs on five signed sums.
#include "gfn_discovery_byte_four_directions.hpp"
#include "gfn_discovery_byte_other_directions.hpp"
#include <iostream>
#include "gfn_discovery_byte_expansion.hpp"
#include <random>
#include <set>
#include <tuple>
#include <string>

#ifdef NDEBUG
#error Enable verification checks.
#endif

namespace {
using Wide = std::int64_t;
using Coeff = std::array<int,8>;
using Matrix = std::array<Coeff,8>;
using Slot = std::array<int,4>;
using Five = std::array<int,5>;
constexpr int base = 256, size = 128;
using four_direction_detail::mod;
using four_direction_detail::inverse;

int centered(Wide x, int q) {
    return mod(x+q/2,q)-q/2;
}

int sign(int x) {
    return x < 0 ? -1 : 1;
}

int index(int x) {
    return std::abs(x)-1;
}

// Every input becoming a valid anchor is a preimage of a shorter valid
// sequence. Lift the interval recursively, including both endpoints.
std::vector<int> anchors(int q, int cap) {
    std::vector<int> pool;
    auto visit = [&](auto& self, int a, int b, int depth) -> void {
        if (!depth) {
            for (int n = a; n <= b; ++n) pool.push_back(n);
            return;
        }
        int wraps = (base+1LL)*cap/q;
        for (int k = -wraps; k <= wraps; ++k) {
            Wide lo = a+Wide(k)*q, hi = b+Wide(k)*q;
            int left = std::max(-cap,int((lo+(lo>0 ? base-1 : 0))/base));
            int right = std::min(cap,int((hi-(hi<0 ? base-1 : 0))/base));
            if (left <= right) self(self,left,right,depth-1);
        }
    };
    visit(visit,-cap,cap,3);
    return pool;
}

int directions(int q, const Coeff& a, const Coeff& b) {
    std::set<int> ratios;
    for (int i = 0; i < 8; ++i) ratios.insert(mod(Wide(a[i])*inverse(b[i],q),q));
    return ratios.size();
}

// A uses slots +1 through +4. B uses three of those, with independent
// signs, and its private +5. Flipping either whole high pack changes
// only the sign of its free field weight. Normalize those signs.
Slot normalize(Slot s) {
    Slot best = s;
    for (int x : {-1,1}) for (int y : {-1,1}) {
        Slot t = s;
        for (int i = 0; i < 4; ++i) {
            if (index(s[i]) == 4) continue;
            if (i >= 2) t[i] *= y;
            if (index(s[i]) >= 2) t[i] *= x;
        }
        best = std::min(best,t);
    }
    return best;
}

struct Layout {
    Slot s;
    int overlap;
    std::vector<int> low;
    explicit Layout(Slot pos) : s(pos) {
        std::set<int> high = {2,3,index(s[2]),index(s[3])};
        overlap = 4-int(high.size());
        for (int k = 0; k < 5; ++k) if (!high.count(k)) low.push_back(k);
        assert(int(low.size()) == overlap+1);
    }

    Five offsets(int q, int x, int y) const {
        Five z{x, centered(Wide(base)*x,q), 0, 0, 0};
        for (int j : {0,1}) {
            int k = index(s[j]);
            z[k] = centered(z[k]+Wide(sign(s[j]))*(j ? base : 1)*y,q);
        }
        return z;
    }
};

std::vector<Layout> layouts() {
    std::set<Slot> all, canonical;
    std::array<int,5> perm{1,2,3,4,5};
    do {
        if (perm[4] == 5) continue;
        for (int mask = 0; mask < 16; ++mask) {
            Slot t{};
            for (int j = 0; j < 4; ++j)
                t[j] = perm[j] * ((mask >> j)&1 ? -1 : 1);
            if (std::find(t.begin(),t.end(),-5) != t.end()) continue;
            all.insert(t);
            canonical.insert(normalize(t));
        }
    } while (std::next_permutation(perm.begin(),perm.end()));
    assert(all.size() == 768);
    std::vector<Layout> result;
    for (auto s : canonical) result.emplace_back(s);
    return result;
}

int cost(int offset) {
    int c = std::abs(offset);
    return c/base+std::min(c%base,base+1-c%base);
}

struct Strip {
    int multiplier, offset, limit;
};

// Each strip constrains one weight by |center(multiplier*W+offset)| <= limit.
// Intersect their preimages without looping over the entire field.
std::vector<int> weights(int q, Strip first, Strip second) {
    if (first.limit > second.limit) std::swap(first,second);
    const int inv = inverse(mod(first.multiplier,q),q);
    int scale = mod(Wide(inv)*second.multiplier,q);
    int shift = centered(second.offset-Wide(scale)*(first.limit+first.offset),q);
    std::vector<int> found;
    byte_expansion::intervals(q,scale,shift,2*first.limit,second.limit,found);
    for (int& k : found) {
        k = mod(Wide(inv)*(k-first.limit-first.offset),q);
        assert(std::abs(centered(Wide(k)*first.multiplier+first.offset,q)) <= first.limit);
        assert(std::abs(centered(Wide(k)*second.multiplier+second.offset,q)) <= second.limit);
    }
    return found;
}

struct Lift {
    int x, y, lower, pure;
    Five low;

    int norm(int q, const Layout& layout, int w, int v) const {
        std::array<Wide,5> sums{};
        for (int i = 0; i < 5; ++i) sums[i] = low[i];
        for (int j : {2,3}) {
            // Reduce before multiplication by the radix.
            sums[j] += Wide(centered(Wide(x)*w,q))*(j==2 ? 1 : base);
            sums[index(layout.s[j])] += Wide(centered(Wide(y)*v,q))*
                                       sign(layout.s[j])*(j==2 ? 1 : base);
        }
        Wide total = 0;
        for (auto n : sums) total += std::abs(centered(n,q));
        return int(std::min<Wide>(total,q));
    }

    std::array<Strip,2> strips(int q, const Layout& map, int bound) const {
        int room = bound-pure;
        const Slot& s = map.s;
        if (map.overlap == 1) {
            int shared = index(s[2]);
            int free = 3;
            if (shared != 2 && shared != 3) {
                shared = index(s[3]);
                free = 2;
            }
            assert(shared == 2 || shared == 3);
            const int u = 5-shared;
            const int v = index(s[free]);
            return {Strip{centered(Wide(x)*(u==2 ? 1 : base),q),low[u],room},
                    Strip{centered(Wide(y)*(free==2 ? 1 : base),q),sign(s[free])*low[v],room}};
        }
        assert(!map.overlap);
        // With disjoint high slots each translated pair has a known
        // difference between its second digit and base times its first.
        int a = low[2], b = low[3], c = sign(s[2])*low[index(s[2])];
        int d = sign(s[3])*low[index(s[3])];
        int f = centered(b-Wide(base)*a,q), g = centered(d-Wide(base)*c,q);
        // Integrality of the linear relation bounds the first coordinate
        // to an interval centered at the nearest integer to -offset/base.
        auto strip = [&](int weight, int shift, int offset, int budget) {
            int near = (offset + sign(offset)*(base/2))/base;
            int error = std::abs(offset-base*near);
            return Strip{weight,centered(Wide(shift)+near,q),(budget+error)/base};
        };
        return {strip(x,a,f,room-cost(g)),strip(y,c,g,room-cost(f))};
    }
};

int second_bound(int q, int lower, int radius) {
    using Exact = __int128_t;
    Exact product = Exact(120)*q*q*q;
    auto valid = [&](int n) { return Exact(lower)*n*n*n*n <= product; };
    int lo = radius, hi = 2*radius;
    assert(lower > 0 && lower <= radius && valid(lo) && !valid(hi));
    while (hi-lo > 1) {
        int mid = (lo+hi)/2;
        if (valid(mid)) lo = mid;
        else hi = mid;
    }
    return lo;
}

bool compatible(const Layout& layout, const Slot& a, const Slot& b) {
    for (int j = 0; j < 4; ++j) {
        int k = index(layout.s[j]);
        if (k != 4 && a[k] != sign(layout.s[j])*b[j]) return false;
    }
    return true;
}

bool matches(int q, const Layout& layout, int w, int v, int a, int b) {
    auto left = byte_expansion::expansions(q,w,a);
    auto right = byte_expansion::expansions(q,v,b);
    for (auto x : left) for (auto y : right)
        if (compatible(layout,x,y)) return true;
    return false;
}

struct Stats {
    Wide total = 0, zero = 0, zero_pass = 0;
    std::array<Wide,3> pure{}, pass{};
    Wide longer = 0, long_overlap = 0, pairs = 0, both = 0, tested = 0, found = 0;
    Wide fallback_tested = 0, norms = 0, dependent = 0;
    int min_peak = 0;
    std::set<std::pair<int,int>> solutions;
};

bool possible_low(int q, int cap, int x, int y) {
    for (int u : {x,centered(Wide(base)*x,q)}) {
        if (std::abs(u) <= cap) return true;
        for (int v : {y,centered(Wide(base)*y,q)}) {
            if (std::abs(v) <= cap || std::abs(centered(Wide(u)+v,q)) <= cap
                                   || std::abs(centered(Wide(u)-v,q)) <= cap) return true;
        }
    }
    return false;
}

struct Search {
    int q, radius, upper;
    Coeff a,b;
    const std::vector<Layout>& maps;
    Stats stats;
    std::map<Slot,std::vector<Lift>> selected;
    bool dump;

    int peak(int x, int y) const {
        int highest = 0;
        for (int i = 0; i < 8; ++i) {
            int z = centered(Wide(x)*a[i]+Wide(y)*b[i],q);
            for (int j = 0; j < 4; ++j) {
                highest = std::max(highest,std::abs(z));
                z = centered(Wide(z)*base,q);
            }
        }
        return highest;
    }

    void visit(int lambda, int mu) {
        int x = centered(lambda,q), y = centered(mu,q);
        assert(x || y);
        if (x < 0 || (!x && y < 0)) return;
        int top = peak(x,y);
        assert(top && top <= upper*size);
        int floor = (top+size-1)/size;
        if (floor <= radius) {
            ++stats.total;
            if (!stats.min_peak || top < stats.min_peak) stats.min_peak = top;
        }
        if (!x || !y) {
            if (floor <= radius) ++stats.zero;
            int w = x ? x : y;
            if (std::abs(w)+std::abs(centered(Wide(w)*base,q)) <= upper)
                ++stats.zero_pass;
            return;
        }
        if (!possible_low(q,upper,x,y)) return;
        if (dump) std::cout << "Z " << x << ' ' << y << '\n';
        for (const Layout& map : maps) {
            Five low = map.offsets(q,x,y);
            int pure = 0;
            for (int k : map.low) pure += std::abs(low[k]);
            if (pure > upper) continue;
            if (pure <= radius && floor <= radius) ++stats.pure[map.overlap];
            int minimum = pure;
            if (!map.overlap) {
                int f = centered(low[3]-Wide(base)*low[2],q);
                int g = centered(Wide(sign(map.s[3]))*low[index(map.s[3])]
                        -Wide(base)*sign(map.s[2])*low[index(map.s[2])],q);
                minimum += cost(f)+cost(g);
            }
            int lower = std::max(minimum,floor);
            if (lower <= radius) ++stats.pass[map.overlap];
            if (lower <= upper) selected[map.s].push_back({x,y,lower,pure,low});
        }
    }

    void check_weights(const Layout& layout, int w, int v) {
        ++stats.tested;
        if (stats.tested <= 8) {
            std::cout << "Check " << q << " " << w << " " << v;
            for (int p : layout.s) std::cout << " " << p;
            std::cout << "\n";
        }
        for (int i = 0; i < 8; ++i) {
            int left = a[i], right = b[i];
            for (int j = 0; j < 4; ++j) {
                if (!matches(q,layout,w,v,left,right)) return;
                left = centered(Wide(base)*left,q);
                right = centered(Wide(base)*right,q);
            }
        }
        ++stats.found;
        stats.solutions.emplace(w,v);
        std::cout << "Solution " << q << " " << w << " " << v;
        for (int p : layout.s) std::cout << " " << p;
        std::cout << std::endl;
    }

    // When Minkowski II permits a longer second vector, use only the
    // first vector. Join the two weight lists on a shared signed triple
    // at a pivot where neither digit expansion has a trivial low pack.
    void single(const Layout& layout, const Lift& point) {
        const Slot& s = layout.s;
        std::array<Strip,2> ranges = point.strips(q,layout,radius);
        int left = 0, right = 0, best = 0;
        for (int i = 0; i < 8; ++i) {
            int x = a[i], y = b[i];
            for (int j = 0; j < 4; ++j) {
                x = centered(x,q);
                y = centered(y,q);
                int score = std::min(std::abs(x),std::abs(y));
                if (score > best) {
                    left = x;
                    right = y;
                    best = score;
                }
                x = centered(Wide(base)*x,q);
                y = centered(Wide(base)*y,q);
            }
        }
        assert(best > byte_expansion::limit);
        auto list = [&](Strip strip, int target, bool first) {
            std::vector<std::pair<int,int>> records;
            int inv = inverse(mod(strip.multiplier,q),q);
            for (int i = -strip.limit; i <= strip.limit; ++i) {
                int w = mod(Wide(inv)*(i-strip.offset),q);
                for (auto digits : byte_expansion::expansions(q,w,target)) {
                    int key = 0;
                    for (int k = 0; k < 4; ++k) {
                        if (index(s[k]) == 4) continue;
                        int digit = first ? digits[index(s[k])] : sign(s[k])*digits[k];
                        key = key*(2*size+1)+digit+size;
                    }
                    records.emplace_back(key,w);
                }
            }
            std::sort(records.begin(),records.end());
            return records;
        };
        auto lefts = list(ranges[0],left,true);
        auto rights = list(ranges[1],right,false);
        auto start = rights.begin();
        for (auto [key,w] : lefts) {
            while (start != rights.end() && start->first < key) ++start;
            for (auto r = start; r != rights.end() && r->first == key; ++r) {
                if (point.norm(q,layout,w,r->second) > radius) continue;
                ++stats.fallback_tested;
                check_weights(layout,w,r->second);
            }
        }
    }

    // The five digit rows have full rank. Otherwise a basis subset
    // would give an arbitrary four-sum decoder. Rationally proportional
    // lifted targets therefore cannot come from independent short lifts.
    bool dependent(const Lift& u, const Lift& v) const {
        if (mod(Wide(u.x)*v.y-Wide(u.y)*v.x,q)) return false;
        int p = 0, r = 0;
        for (int i = 0; i < 8; ++i) {
            int left = centered(Wide(u.x)*a[i]+Wide(u.y)*b[i],q);
            int right = centered(Wide(v.x)*a[i]+Wide(v.y)*b[i],q);
            for (int j = 0; j < 4; ++j) {
                if (!p && left) {
                    p = left;
                    r = right;
                }
                if (Wide(p)*right != Wide(r)*left) return false;
                left = centered(Wide(base)*left,q);
                right = centered(Wide(base)*right,q);
            }
        }
        assert(p && r);
        return true;
    }

    void solve() {
        for (auto& [s,points] : selected) {
            Layout layout(s);
            for (const Lift& u : points) {
                if (u.lower > radius) continue;
                int cap = second_bound(q,u.lower,radius);
                if (cap > upper) {
                    ++stats.longer;
                    if (layout.overlap) ++stats.long_overlap;
                    single(layout,u);
                    continue;
                }
                auto a1 = u.strips(q,layout,radius);
                for (const Lift& v : points) {
                    if (&u == &v || v.lower > cap) continue;
                    ++stats.pairs;
                    if (dependent(u,v)) {
                        ++stats.dependent;
                        continue;
                    }
                    auto a2 = v.strips(q,layout,cap);
                    auto first = weights(q,a1[0],a2[0]);
                    if (first.empty()) continue;
                    auto second = weights(q,a1[1],a2[1]);
                    if (second.empty()) continue;
                    ++stats.both;
                    for (int w : first) for (int z : second) {
                        int n = u.norm(q,layout,w,z);
                        if (n > radius) continue;
                        int m = v.norm(q,layout,w,z);
                        if (m > cap) continue;
                        ++stats.norms;
                        if (n < u.lower || m < v.lower || n > m || m > second_bound(q,n,radius)) continue;
                        check_weights(layout,w,z);
                    }
                }
            }
        }
    }
};

template<class Visit>
void enumerate(int n, int q, int cap, const Coeff& a, const Coeff& b,
               const std::vector<int>& pool, Visit visit) {
    if (n == 2) two_directions(q,cap,a,b,pool,visit);
    else if (n == 4) four_directions(q,cap,a,b,pool,visit);
    else {
        assert(n == 8);
        eight_directions(q,cap,a,b,pool,visit);
    }
}

void scan(int q, int radius, const Matrix& rows, int first, int last, int percent, int partner) {
    assert(2LL*(base+1)*radius < q);
    auto maps = layouts();
    for (int n : {2,4,8}) {
        int upper = n == 8 ? radius : percent*radius/100;
        assert(upper >= radius && 2LL*(base+1)*upper < q);
        if (partner >= 0 && directions(q,rows[first],rows[partner]) != n) continue;
        auto pool = anchors(q,size*upper*(n==8 ? 2 : 1));
        std::cout << "Pool " << q << " " << n << " " << pool.size() << std::endl;
        for (int i = first; i <= last; ++i) for (int j = i+1; j < 8; ++j) {
            if (directions(q,rows[i],rows[j]) != n) continue;
            if (partner >= 0 && j != partner) continue;
            Search test{q,radius,upper,rows[i],rows[j],maps,{},{},partner >= 0};
            if (test.dump)
                std::cout << "P " << q << " " << i << " " << j << " " << radius << " " << upper << "\n";
            enumerate(n,q,size*upper,rows[i],rows[j],pool,
                      [&](int x,int y){ test.visit(x,y); });
            auto& t = test.stats;
            std::cout << "Pair " << q << " " << i << " " << j << " " << n
                      << " " << t.total << " " << t.min_peak << " " << t.zero
                      << " " << t.zero_pass;
            for (auto c : t.pure) std::cout << " " << c;
            for (auto c : t.pass) std::cout << " " << c;
            std::cout << std::endl;
            // These branches require separate treatment if the input changes.
            assert(!t.zero_pass && !t.pass[2]);
            if (partner == -2) continue; // Reproduce the projection-only scan.
            test.solve();
            std::cout << "Join " << q << " " << i << " " << j << " " << t.longer << " "
                      << t.long_overlap << " " << t.fallback_tested << " " << t.pairs << " "
                      << t.dependent << " " << t.both << " " << t.norms << " " << t.tested
                      << " " << t.found << std::endl;
        }
    }
}
// Compare the preimage and strip routines with direct enumeration. Include
// both exact equalities and intervals crossing the centered representative.
void check_intervals() {
    std::mt19937 rng(1256);
    for (int q : {17,97,257,65537}) {
        for (int cap : {0,q/10,q/6,q/3,q/2}) {
            auto actual = anchors(q,cap);
            std::sort(actual.begin(),actual.end());
            std::vector<int> expected;
            for (int z = -cap; z <= cap; ++z) {
                int peak = 0, t = z;
                for (int j = 0; j < 4; ++j) {
                    peak = std::max(peak,std::abs(t));
                    t = centered(Wide(t)*base,q);
                }
                if (peak <= cap) expected.push_back(z);
            }
            assert(actual == expected);
        }
        auto strip = [&](int limit) {
            return Strip{centered(1+rng()%(q-1),q),centered(rng(),q),limit};
        };
        for (int i = 0; i < 64; ++i) {
            Strip a = strip(i % 4 ? int(rng()%(q/2+1)) : i/4);
            Strip b = strip(i % 3 ? int(rng()%(q/2+1)) : 0);
            a.limit = std::min(a.limit,q/2);
            auto actual = weights(q,a,b);
            std::sort(actual.begin(),actual.end());
            std::vector<int> expected;
            for (int k = 0; k < q; ++k) {
                if (std::abs(centered(Wide(k)*a.multiplier+a.offset,q)) <= a.limit &&
                    std::abs(centered(Wide(k)*b.multiplier+b.offset,q)) <= b.limit)
                    expected.push_back(k);
            }
            assert(actual == expected);
        }
    }
    std::cout << "Verified 20 anchor pools and 256 strip intersections\n";
}

void check_layouts() {
    constexpr int q = 1103626241;
    const auto maps = layouts();
    std::array<int,3> counts{};
    for (const auto& layout : maps) {
        ++counts[layout.overlap];
        // Encode the same five signed bytes into both outputs independently.
        Five digits{-128,-17,0,63,128};
        for (int i = 0; i < 5; ++i) {
            std::rotate(digits.begin(),digits.begin()+1,digits.end());
            Slot right{};
            for (int j = 0; j < 4; ++j)
                right[j] = sign(layout.s[j])*digits[index(layout.s[j])];
            auto pack = [&](const auto& d, Wide weight) {
                return mod(d[0]+base*d[1]+weight*(d[2]+base*d[3]),q);
            };
            assert(matches(q,layout,65536,q-65537,pack(digits,65536),pack(right,-65537)));
        }
        if (layout.overlap == 2) continue;
        // Form the exact integer projection by summing both decoder rows.
        // Tighten the budget all the way to its norm before deriving strips.
        constexpr int x = 2, y = -3, w = 61, v = -37;
        const Slot left{x,base*x,x*w,base*x*w}, right{y,base*y,y*v,base*y*v};
        Five sum{};
        for (int j = 0; j < 4; ++j) {
            sum[j] += left[j];
            sum[index(layout.s[j])] += sign(layout.s[j])*right[j];
        }
        int norm = 0, pure = 0;
        for (int z : sum) norm += std::abs(z);
        for (int k : layout.low) pure += std::abs(sum[k]);
        Lift point{x,y,0,pure,layout.offsets(q,x,y)};
        assert(point.norm(q,layout,w,v) == norm);
        auto ranges = point.strips(q,layout,norm);
        for (int i : {0,1}) {
            auto r = ranges[i];
            assert(std::abs(centered(Wide(r.multiplier)*(i ? v : w)+r.offset,q)) <= r.limit);
        }
    }
    std::cout << "Verified planted layouts by overlap";
    for (int c : counts) std::cout << " " << c;
    std::cout << "\n";

    // For W = B^2, V = 1/W, taking output b = -V*a exchanges the
    // two digit packs with signs reversed. Keep one duplicate private.
    // The projection a + W*b cancels except on the two private slots.
    constexpr int w = base*base;
    const int v = inverse(w,q);
    const Layout exchange({-3,-4,-1,5});
    Lift lift{1,w,0,base,exchange.offsets(q,1,w)};
    assert(lift.norm(q,exchange,w,v) == 2*base);
    Search planted{q,2*base,2*base,{},{},maps,{},{},false};
    for (int i = 0; i < 8; ++i) {
        planted.a[i] = w+i+1;
        planted.b[i] = mod(-Wide(v)*planted.a[i],q);
    }
    std::cout << "Synthetic fallback control (expect planted solution)\n";
    planted.single(exchange,lift);
    // Several compatible pivot expansions can produce the same weights.
    assert(planted.stats.solutions.size() == 1);
    assert(planted.stats.solutions.count({w,v}));
    std::cout << "Verified synthetic fallback across 32 inputs\n";
}
} // namespace

int main(int argc, char** argv) {
    if (argc == 2 && std::string(argv[1]) == "--self-test") {
        check_intervals();
        check_layouts();
        return 0;
    }
    int q, radius;
    Matrix rows;
    while (std::cin >> q >> radius) {
        for (auto& row : rows) for (int& x : row) std::cin >> x;
        assert(std::cin);
        scan(q,radius,rows,argc > 1 ? std::stoi(argv[1]) : 0,argc > 2 ? std::stoi(argv[2]) : 6,
             argc > 3 ? std::stoi(argv[3]) : 110,argc > 4 ? std::stoi(argv[4]) : -1);
    }
}
