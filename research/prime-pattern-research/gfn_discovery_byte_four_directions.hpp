// Generate the small projections of a staged inverse pair with four directions.
#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <map>
#include <vector>

namespace four_direction_detail {
using Wide = std::int64_t;
using Row = std::array<int,8>;
using Pair = std::array<int,2>;
using Forms = std::array<Pair,2>;

inline int mod(Wide x, int q) {
    const int r = int(x%q);
    return r < 0 ? r+q : r;
}

inline int inverse(int x, int q) {
    int result = 1;
    for (int n = q-2; n; n >>= 1) {
        if (n&1) result = mod(Wide(result)*x,q);
        x = mod(Wide(x)*x,q);
    }
    return result;
}

struct Basis {
    Forms forms;
    Pair lambda, mu;
};

// Select two anchor word values x,y (up to sign). The other two word
// values are linear forms in x,y. Sorting and negating these forms
// preserves the absolute bounds, so equivalent pairs reuse one join.
inline Basis canonical(int q, const Row& a, const Row& b) {
    std::vector<Pair> words;
    for (int i = 0; i < 8; ++i) {
        Pair p{a[i], b[i]};
        assert(0 < p[0] && p[0] < q && 0 < p[1] && p[1] < q);
        if (p[0] > q/2) p = {q-p[0], q-p[1]};
        if (std::find(words.begin(),words.end(),p) == words.end()) words.push_back(p);
    }
    assert(words.size() == 4);
    Basis best{};
    for (auto u : words) for (auto v : words) {
        if (u == v) continue;
        const int det = mod(Wide(u[0])*v[1]-Wide(v[0])*u[1],q);
        assert(det != 0);
        const int inv = inverse(det,q);
        for (int sign : {-1,1}) {
            Basis basis{};
            basis.lambda = {mod(Wide(inv)*v[1],q),mod(-Wide(sign)*inv*u[1],q)};
            basis.mu = {mod(-Wide(inv)*v[0],q),mod(Wide(sign)*inv*u[0],q)};
            int index = 0;
            for (auto w : words) {
                if (w == u || w == v) continue;
                Pair form{};
                for (int j = 0; j < 2; ++j)
                    form[j] = mod(Wide(w[0])*basis.lambda[j]+Wide(w[1])*basis.mu[j],q);
                assert(form[0] && form[1]);
                if (form[0] > q/2) form = {q-form[0], q-form[1]};
                basis.forms[index++] = form;
            }
            if (basis.forms[1] < basis.forms[0]) std::swap(basis.forms[0],basis.forms[1]);
            if (!best.forms[0][0] || basis.forms < best.forms) best = basis;
        }
    }
    return best;
}

struct Point {
    int anchor, first, second;
};

// With 2*bins*cap < q, a radius-cap interval can reach only its own
// circular bin and the neighbor on its side of the midpoint.
template<int bins>
inline int key(int x, int q) {
    int code = 0;
    for (int j = 0; j < 4; ++j) {
        code = bins*code+int(Wide(bins)*x/q);
        x = int(256LL*x%q);
    }
    return code;
}

template<int bins>
inline std::array<int,16> neighbors(int x, int q) {
    std::array<int,16> codes{};
    for (int count = 1; count < 16; count *= 2) {
        const int half = int(2LL*bins*x/q);
        const int bin = half/2;
        const int other = (bin+(half%2 ? 1 : bins-1))%bins;
        for (int k = 0; k < count; ++k) {
            const int prefix = bins*codes[k];
            codes[k] = prefix+bin;
            codes[k+count] = prefix+other;
        }
        x = int(256LL*x%q);
    }
    return codes;
}

template<int bins>
inline std::vector<Pair> join_with_bins(int q, int cap, const Forms& forms,
                                        const std::vector<int>& pool) {
    static_assert(4 <= bins && bins <= 6);
    auto point = [&](int x, int j) {
        const Wide value = j ? -Wide(x) : Wide(x);
        return Point{x,mod(forms[0][j]*value,q),mod(forms[1][j]*value,q)};
    };
    std::vector<Pair> matches;
    auto check = [&](Point x, Point y) {
        if (x.anchor == 0 && y.anchor <= 0) return;
        // For each pair keep only the first nonzero anchor positive.
        int u = std::abs(x.first-y.first), v = std::abs(x.second-y.second);
        for (int j = 0; j < 4; ++j) {
            if ((u > cap && u < q-cap) || (v > cap && v < q-cap)) return;
            u = int(256LL*u%q);
            v = int(256LL*v%q);
        }
        matches.push_back({x.anchor,y.anchor});
    };
    if (2LL*bins*cap >= q || pool.size() < 256) {
        for (int x : pool) if (x >= 0)
            for (int y : pool) check(point(x,0),point(y,1));
        return matches;
    }

    constexpr int side = bins*bins*bins*bins;
    std::vector<int> offsets(side*side+1);
    auto bucket = [&](Point y) { return key<bins>(y.first,q)*side+key<bins>(y.second,q); };
    for (int y : pool) ++offsets[bucket(point(y,1))];
    for (int i = 1; i <= side*side; ++i) offsets[i] += offsets[i-1];
    std::vector<Point> table(pool.size());
    for (int y : pool) {
        const auto entry = point(y,1);
        table[--offsets[bucket(entry)]] = entry;
    }

    // Batch queries by the first three half-bin indices for cache locality.
    constexpr int halves = 2*bins;
    std::vector<std::vector<Point>> groups(halves*halves*halves);
    for (int x : pool) if (x >= 0) {
        const auto entry = point(x,0);
        int group = 0, value = entry.first;
        for (int i = 0; i < 3; ++i) {
            group = group*halves+int(Wide(halves)*value/q);
            value = int(256LL*value%q);
        }
        groups[group].push_back(entry);
    }
    for (const auto& group : groups) for (Point x : group) {
        const auto first = neighbors<bins>(x.first,q), second = neighbors<bins>(x.second,q);
        for (int u : first) for (int v : second) {
            const int k = u*side+v;
            for (int j = offsets[k]; j < offsets[k+1]; ++j) check(x,table[j]);
        }
    }
    return matches;
}

inline std::vector<Pair> join(int q, int cap, const Forms& forms, const std::vector<int>& pool) {
    if (12LL*cap < q) return join_with_bins<6>(q,cap,forms,pool);
    if (10LL*cap < q) return join_with_bins<5>(q,cap,forms,pool);
    return join_with_bins<4>(q,cap,forms,pool);
}

inline const std::vector<Pair>& anchors(int q, int cap, const Forms& forms,
                                        const std::vector<int>& pool) {
    // Cache one field and threshold only. Eight physical pairs reduce to
    // two different sets of forms. The pool must contain the full signed
    // list of permitted anchors for this q and cap, including zero.
    static thread_local std::map<Forms,std::vector<Pair>> cache;
    static thread_local int field = 0, radius = 0;
    if (q != field || cap != radius) {
        cache.clear();
        field = q;
        radius = cap;
    }
    const auto found = cache.find(forms);
    if (found != cache.end()) return found->second;
    return cache.emplace(forms,join(q,cap,forms,pool)).first->second;
}
} // namespace four_direction_detail

// q is prime. Report every nonzero (lambda,mu) in [0,q)^2, both signs,
// exactly once. The caller supplies all four-shift anchors in [-cap,cap].
template<class Visit>
void four_directions(int q, int cap, const std::array<int,8>& a, const std::array<int,8>& b,
                     const std::vector<int>& pool, Visit visit) {
    using namespace four_direction_detail;
    const auto basis = canonical(q,a,b);
    const auto& pairs = anchors(q,cap,basis.forms,pool);
    for (Pair x : pairs) {
        auto evaluate = [&](Pair f) { return mod(Wide(f[0])*x[0]+Wide(f[1])*x[1],q); };
        const int lambda = evaluate(basis.lambda), mu = evaluate(basis.mu);
        visit(lambda,mu);
        visit(lambda ? q-lambda : 0, mu ? q-mu : 0);
    }
}
