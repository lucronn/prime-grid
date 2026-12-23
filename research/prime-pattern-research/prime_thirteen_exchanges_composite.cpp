// Exhaustive six-entry exchanges for composite row denominators.
// Compile as C++17 with assertions. Output is compatible with prime_thirteen_exchanges_replay.py.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <vector>

#ifdef NDEBUG
#error Keep assertions enabled
#endif

namespace {
using I = std::int64_t;
using Wide = __int128;
using Six = std::array<int, 6>;
using Triple = std::array<int, 3>;
using Totals = std::array<int, 4>;
using Index = std::map<Totals, std::vector<Six>>;

int mod(I n, int m) {
    int r = int(n % m);
    return r < 0 ? r+m : r;
}

int inverse(int x, int m) {
    int u = 1, v = 0, a = x, b = m;
    while (b) {
        const int q = a/b;
        a -= q*b;
        u -= q*v;
        std::swap(a,b);
        std::swap(u,v);
    }
    return a == 1 ? mod(u,m) : 0;
}

Index targets() {
    Index rows;
    for (int mask = 0; mask < 8192; ++mask) {
        if (__builtin_popcount(mask) != 6) continue;
        Six points{};
        Totals sums{};
        int used = 0;
        for (int i = 0; i < 13; ++i) {
            if (!(mask & (1<<i))) continue;
            points[used++] = i-6;
            int term = 1;
            for (auto &s : sums) s += (term *= i-6);
        }
        rows[sums].push_back(points);
    }
    return rows;
}

struct Power {
    int p, value;
};

std::vector<Power> factors(int n) {
    std::vector<Power> result;
    for (int p = 2; p <= n; ++p) {
        if (n % p) continue;
        int value = 1;
        while (n % p == 0) {
            n /= p;
            value *= p;
        }
        result.push_back({p,value});
    }
    return result;
}

I sixth(I x) {
    const I cube = x*x*x;
    return cube*cube;
}

// A primitive profile contains the six roots of X^6+aX+b.
// At higher powers all initial roots in the requested range are simple.
// Vary the next digits of a,b freely, lifting each root by the derivative.
template<class Visit>
void next_power(Power f, int m, int a, int b, Six roots, Visit &visit) {
    if (m == f.value) {
        visit(roots);
        return;
    }
    Six residual{}, inv{};
    for (int i = 0; i < 6; ++i) {
        const I x = roots[i];
        const I y = sixth(x)+a*x+b;
        assert(y % m == 0);
        residual[i] = int((y/m) % f.p);
        inv[i] = inverse(int((6*x*x*x*x*x+a) % f.p), f.p);
        assert(inv[i]);
    }
    for (int da = 0; da < f.p; ++da) {
        for (int db = 0; db < f.p; ++db) {
            Six lifted{};
            for (int i = 0; i < 6; ++i) {
                const int digit = mod(-I(inv[i])*(residual[i]+da*roots[i]+db), f.p);
                lifted[i] = roots[i]+m*digit;
            }
            next_power(f, m*f.p, a+m*da, b+m*db, lifted, visit);
        }
    }
}

template<class Visit>
void profiles(Power f, Visit visit) {
    int p = f.p;
    assert(p >= 7 && p <= 212);
    std::vector<Six> roots(p);
    std::vector<int> sizes(p);
    for (int a = 0; a < p; ++a) {
        std::fill(sizes.begin(), sizes.end(), 0);
        for (I r = 0; r < p; ++r) {
            int b = mod(-sixth(r)-a*r, p);
            if (!a && !b) continue;
            int &n = sizes[b];
            roots[b][n++] = int(r);
            if ((6*r*r*r*r*r+a) % p == 0) roots[b][n++] = int(r);
            assert(n <= 6);
        }
        for (int b = 0; b < p; ++b)
            if (sizes[b] == 6) next_power(f, p, a, b, roots[b], visit);
    }
}

struct Search {
    int L, radius = 0;
    const Index &index;
    std::vector<int> inv;
    std::vector<unsigned> buckets;
    I count = 0, solved = 0, pairs = 0, lifts = 0, hits = 0;

    Search(int denominator, const Index &rows) :
        L(denominator), index(rows), inv(L), buckets((L+15)/16) {
        assert(7 <= L && L <= 14641);
        for (int i = 1; i < L; ++i) inv[i] = inverse(i,L);
        const I l2 = I(L)*L;
        // Projection bound using all thirteen centered positions.
        while (true) {
            I y = radius+1, square = y*y;
            if (Wide(square)*square > 17*Wide(l2)*square+1652*Wide(l2)*l2) break;
            ++radius;
        }
        assert(7*L <= radius && radius < 8*L);
    }

    void write(const Six &removed, const Six &points, int sign) {
        ++hits;
        std::cout << L;
        for (int i = 0; i < 6; ++i)
            std::cout << ' ' << 6+sign*removed[sign == 1 ? i : 5-i];
        for (int i = 0; i < 6; ++i)
            std::cout << ' ' << 6*L+sign*points[sign == 1 ? i : 5-i];
        std::cout << '\n';
    }

    void test(Six points, bool reflect) {
        std::sort(points.begin(), points.end());
        if (std::adjacent_find(points.begin(), points.end()) != points.end()) return;
        std::array<Wide,4> total{};
        for (I x : points) {
            if (std::abs(x) > radius || (x % L == 0 && std::abs(x) <= 6*L)) return;
            Wide term = 1;
            for (auto &s : total) s += (term *= x);
        }
        Totals key{};
        I scale = 1;
        for (int j = 0; j < 4; ++j) {
            scale *= L;
            if (total[j] % scale) return;
            key[j] = int(total[j]/scale);
        }
        ++lifts;
        auto it = index.find(key);
        if (it == index.end()) return;
        for (const Six &removed : it->second) {
            write(removed, points, 1);
            if (reflect) write(removed, points, -1);
        }
    }

    // With offsets t=h+8, solve for t3,t4,t5 given t0,t1,t2.
    // A bucket stores which t2 can put the first pivot in [0,15].
    void bounded(const Six &r, const Triple &start, const std::array<Triple,3> &delta,
                 bool reflect) {
        std::array<int,16> slots{};
        for (int t = 0; t < 16; ++t) {
            slots[t] = mod(-t*delta[2][0],L)/16;
            buckets[slots[t]] |= 1u<<t;
        }
        for (int u = 0; u < 16; ++u) {
            int x = r[0]+(u-8)*L;
            if (std::abs(x) > radius) continue;
            int base = mod(start[0]+u*delta[0][0],L);
            for (int v = 0; v < 16; ++v) {
                int y = r[1]+(v-8)*L;
                if (std::abs(y) <= radius) {
                    ++pairs;
                    // -t2*delta must lie in [base-15,base] cyclically.
                    unsigned mask = buckets[base/16];
                    if (L < 16) {
                        mask = 65535;
                    } else if (base >= 15) {
                        mask |= buckets[(base-15)/16];
                    } else {
                        mask |= buckets.back() | buckets[(base+L-15)/16];
                    }
                    while (mask) {
                        const int w = __builtin_ctz(mask);
                        mask &= mask-1;
                        int first = (base+w*delta[2][0]) % L;
                        if (first > 15) continue;
                        Six points{x,y,r[2]+(w-8)*L,0,0,0};
                        int second = (start[1]+u*delta[0][1]+v*delta[1][1]+w*delta[2][1]) % L;
                        if (second > 15) continue;
                        int third = (start[2]+u*delta[0][2]+v*delta[1][2]+w*delta[2][2]) % L;
                        for (int i = first; i <= 15; i += L) {
                            points[3] = r[3]+(i-8)*L;
                            for (int j = second; j <= 15; j += L) {
                                points[4] = r[4]+(j-8)*L;
                                for (int k = third; k <= 15; k += L) {
                                    points[5] = r[5]+(k-8)*L;
                                    test(points, reflect);
                                }
                            }
                        }
                    }
                }
                base += delta[1][0];
                if (base >= L) base -= L;
            }
        }
        for (int slot : slots) buckets[slot] = 0;
    }

    void solve(Six r) {
        ++count;
        std::sort(r.begin(),r.end());
        Six neg{};
        for (int i = 0; i < 6; ++i) neg[i] = r[i] ? L-r[i] : 0;
        std::sort(neg.begin(),neg.end());
        if (neg < r) return;
        ++solved;
        const bool reflect = r < neg;

        // Select three nonzero, distinct residues at every prime at once.
        // The first component has distinct roots, even when another
        // component contains a repeated root.
        int end = 6;
        for (int i = 0; i < end && end > 3;) {
            bool valid = inv[r[i]] != 0;
            for (int j = end; j < 6; ++j)
                valid &= inv[mod(r[i]-r[j],L)] != 0;
            if (valid) std::swap(r[i],r[--end]);
            else ++i;
        }
        assert(end == 3);
        for (int i = 0; i < 6; ++i)
            for (int j = 0; j < i; ++j) assert(r[i] != r[j]);

        Triple rhs{};
        std::array<I,3> sums{};
        for (I x : r) {
            sums[0] += x*x;
            sums[1] += x*x*x;
            sums[2] += x*x*x*x;
        }
        for (int j = 0; j < 3; ++j) {
            assert(sums[j] % L == 0);
            rhs[j] = mod(-(sums[j]/L)*inv[j+2],L);
        }
        // Apply the linear functional X(X-b)(X-c) to the three equations.
        Triple start{};
        std::array<Triple,3> delta{};
        for (int j = 0; j < 3; ++j) {
            I a = r[3+j], b = r[3+(j+1)%3], c = r[3+(j+2)%3];
            auto weight = [b,c](I x) { return x*(x-b)*(x-c); };
            I inverse_weight = inv[mod(weight(a),L)];
            assert(inverse_weight);
            I value = rhs[2]-(b+c)*rhs[1]+b*c*rhs[0];
            for (int i = 0; i < 3; ++i) {
                delta[i][j] = mod(-inverse_weight*weight(r[i]),L);
                value += 8*weight(r[i]);
            }
            start[j] = mod(value*inverse_weight+8,L);
        }
        bounded(r,start,delta,reflect);
    }

    // Every factor after the first may permute its six roots freely.
    // Fixing the order at the first factor removes six-factorial copies.
    void combine(const std::vector<Power> &f, int i, int m, const Six &r) {
        if (i == int(f.size())) {
            assert(m == L);
            solve(r);
            return;
        }
        int q = f[i].value;
        int coefficient = inverse(m%q,q);
        profiles(f[i], [&](Six local) {
            std::sort(local.begin(),local.end());
            do {
                Six combined{};
                for (int j = 0; j < 6; ++j)
                    combined[j] = r[j]+m*mod(I(local[j]-r[j])*coefficient,q);
                combine(f,i+1,m*q,combined);
            } while (std::next_permutation(local.begin(),local.end()));
        });
    }

    void run(const std::vector<Power> &f) {
        profiles(f.front(), [&](Six roots) {
            assert(std::adjacent_find(roots.begin(),roots.end()) == roots.end());
            combine(f,1,f.front().value,roots);
        });
        std::cerr << L << ' ' << count << ' ' << solved << ' ' << pairs << ' '
                  << lifts << ' ' << hits << '\n';
    }
};
} // namespace

int main() {
    auto index = targets();
    std::cerr << "L profiles solved pairs lifts hits\n";
    for (int L = 7; L <= 14641; ++L) {
        if (L/std::gcd(L,30030) > 1489 || std::gcd(L,30) > 1) continue;
        auto f = factors(L);
        if (L > 1489 && f.size() > 1) continue;
        if (L == f.front().p && L > 43) continue;
        Search search(L,index);
        search.run(f);
    }
}
