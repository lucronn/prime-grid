// Small projections of staged inverse pairs with two or eight word directions.
#pragma once
#include "gfn_discovery_byte_four_directions.hpp"

namespace other_direction_detail {
using four_direction_detail::inverse;
using four_direction_detail::mod;
using four_direction_detail::Pair;
using four_direction_detail::Row;
using four_direction_detail::Wide;

inline bool fits(int q, int cap, Wide word) {
    int value = mod(word,q);
    for (int j = 0; j < 4; ++j) {
        if (value > cap && value < q-cap) return false;
        value = int(256LL*value%q);
    }
    return true;
}

// Each direction has one independent anchor. Multiples of that anchor
// must satisfy the same four bounds. Signs do not affect these tests.
inline std::vector<int> filter(int q, int cap, const std::vector<int>& pool,
                               const std::vector<int>& factors, bool nonnegative) {
    std::vector<int> result;
    for (int x : pool) {
        if (nonnegative && x < 0) continue;
        bool valid = true;
        for (int factor : factors) {
            if (!fits(q,cap,Wide(x)*factor)) {
                valid = false;
                break;
            }
        }
        if (valid) result.push_back(x);
    }
    return result;
}

inline void add_factor(std::vector<int>& factors, int factor) {
    if (factor != 1 && std::find(factors.begin(),factors.end(),factor) == factors.end())
        factors.push_back(factor);
}

using Profile = std::array<int,4>;
struct Projection {
    int anchor, parity;
    std::array<int,16> magnitudes;
};

// Normalize each row by its first coefficient, identifying signs.
// This also identifies the two outputs of a final inverse butterfly.
inline Profile profile(const Row& row, int q) {
    Profile result{};
    int inv = inverse(row[0],q);
    for (int i = 0; i < 4; ++i) {
        int factor = mod(Wide(row[2*i])*inv,q);
        result[i] = std::min(factor,q-factor);
    }
    return result;
}

inline std::vector<Projection> project(int q, int bound, const Profile& factors,
                                       const std::vector<int>& doubled_pool) {
    std::vector<int> distinct;
    for (int factor : factors) add_factor(distinct,factor);
    std::vector<Projection> result;
    for (int x : filter(q,bound,doubled_pool,distinct,true)) {
        Projection point{x,0,{}};
        for (int i = 0; i < 4; ++i) {
            int value = mod(Wide(x)*factors[i],q);
            for (int j = 0; j < 4; ++j) {
                int magnitude = std::min(value,q-value);
                point.magnitudes[4*i+j] = magnitude;
                point.parity = 2*point.parity + (magnitude&1);
                value = int(256LL*value%q);
            }
        }
        result.push_back(point);
    }
    std::sort(result.begin(),result.end(),[](const Projection& a, const Projection& b) {
        return a.parity < b.parity;
    });
    return result;
}

// The caller supplies the complete signed pool, so the field and bound
// determine it. Keep one field at a time and reuse each normalized row.
inline const std::vector<Projection>& projections(int q, int bound, const Row& row,
                                                  const std::vector<int>& doubled_pool) {
    static thread_local std::map<Profile,std::vector<Projection>> cache;
    static thread_local int field = 0, radius = 0;
    if (q != field || bound != radius) {
        cache.clear();
        field = q;
        radius = bound;
    }
    auto key = profile(row,q);
    auto existing = cache.find(key);
    if (existing != cache.end()) return existing->second;
    return cache.emplace(key,project(q,bound,key,doubled_pool)).first->second;
}

inline bool compatible(const Projection& x, const Projection& y, int bound) {
    for (int j = 0; j < 16; ++j)
        if (x.magnitudes[j] + y.magnitudes[j] > bound) return false;
    return true;
}
} // namespace other_direction_detail

// For prime q and a full signed pool at cap, report each nonzero pair
// (lambda,mu) in [0,q)^2 once. Each retained anchor pair is a solution.
template<class Visit>
void two_directions(int q, int cap, const std::array<int,8>& a, const std::array<int,8>& b,
                    const std::vector<int>& pool, Visit visit) {
    using namespace other_direction_detail;
    std::array<std::vector<int>,2> factors;
    int second = -1;
    const int inv_first = inverse(a[0],q);
    int inv_second = 0;
    for (int i = 1; i < 8; ++i) {
        int factor = mod(Wide(a[i])*inv_first,q);
        bool other = mod(Wide(b[0])*factor,q) != b[i];
        if (other) {
            if (second < 0) {
                second = i;
                inv_second = inverse(a[i],q);
            }
            factor = mod(Wide(a[i])*inv_second,q);
            assert(mod(Wide(b[second])*factor,q) == b[i]);
        }
        add_factor(factors[other],std::min(factor,q-factor));
    }
    assert(second > 0);
    int det = mod(Wide(a[0])*b[second]-Wide(a[second])*b[0],q);
    int inv_det = inverse(det,q);
    auto terms = [&](int direction, int u, int v) {
        std::vector<Pair> result;
        for (int anchor : filter(q,cap,pool,factors[direction],false)) {
            int scaled = mod(Wide(inv_det)*anchor,q);
            result.push_back({mod(Wide(scaled)*u,q),mod(Wide(scaled)*v,q)});
        }
        return result;
    };
    auto left = terms(0,b[second],-a[second]);
    auto right = terms(1,-b[0],a[0]);
    for (Pair x : left) for (Pair y : right) {
        int lambda = mod(Wide(x[0])+y[0],q);
        int mu = mod(Wide(x[1])+y[1],q);
        if (lambda || mu) visit(lambda,mu);
    }
}

// The two words in each adjacent pair equal A+B and ±(A-B), where
// A=lambda*a[2*i] and B=mu*b[2*i]. If 4*cap < q, their sum and
// difference fit the centered interval without wrapping. Thus 2A and
// 2B must have the same parity and magnitudes summing to at most
// 2*cap. These conditions also suffice, independently at every shift.
template<class Visit>
void eight_directions(int q, int cap, const std::array<int,8>& a, const std::array<int,8>& b,
                      const std::vector<int>& doubled_pool, Visit visit) {
    using namespace other_direction_detail;
    if (4LL*cap >= q) {
        // Reduced-field controls can exceed the no-wrap threshold.
        for (int lambda = 0; lambda < q; ++lambda) for (int mu = !lambda; mu < q; ++mu) {
            int i = 0;
            while (i < 8 && fits(q,cap,Wide(lambda)*a[i]+Wide(mu)*b[i])) ++i;
            if (i == 8) visit(lambda,mu);
        }
        return;
    }
    for (int i = 0; i < 8; i += 2) {
        assert((a[i+1] == a[i] && b[i+1] == q-b[i]) ||
               (a[i+1] == q-a[i] && b[i+1] == b[i]));
    }
    const auto& left = projections(q,2*cap,a,doubled_pool);
    const auto& right = projections(q,2*cap,b,doubled_pool);
    int inv_a = inverse(mod(2LL*a[0],q),q);
    int inv_b = inverse(mod(2LL*b[0],q),q);
    auto first = right.begin();
    for (const auto& x : left) {
        while (first != right.end() && first->parity < x.parity) ++first;
        for (auto y = first; y != right.end() && y->parity == x.parity; ++y) {
            if (!x.anchor && !y->anchor) continue;
            if (!compatible(x,*y,2*cap)) continue;
            int lambda = mod(Wide(x.anchor)*inv_a,q);
            int mu = mod(Wide(y->anchor)*inv_b,q);
            // Either sign independently exchanges or negates adjacent words.
            visit(lambda,mu);
            if (lambda) visit(q-lambda,mu);
            if (mu) visit(lambda,q-mu);
            if (lambda && mu) visit(q-lambda,q-mu);
        }
    }
}
