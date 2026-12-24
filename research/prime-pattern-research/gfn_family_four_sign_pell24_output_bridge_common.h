#pragma once

// Exact integer geometry for the two- and three-product Pell bridge searches.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <vector>

#ifdef NDEBUG
#error Enable arithmetic assertions
#endif

namespace bridge {
using Integer = std::int64_t;
using Row = std::array<Integer, 5>;
using Plane = std::array<Row, 2>;
constexpr Row sources{2070, 2067, 2049, 2015, 2010};
constexpr std::array<Integer, 6> fields{2105, 2102, 2097, 2090, 2084, 2081};
constexpr Integer limit = 2235;

inline Integer divisor(const Row& v) {
    Integer d = 0;
    for (Integer x : v) d = std::gcd(d, x);
    return d;
}

inline Row primitive(Row v) {
    Integer d = divisor(v);
    assert(d);
    if (v < Row{}) d = -d;
    for (Integer& x : v) x /= d;
    return v;
}

inline Integer dot(const Row& a, const Row& b) {
    return std::inner_product(a.begin(), a.end(), b.begin(), Integer(0));
}

inline std::vector<Row> words() {
    std::vector<Row> result;
    // Every admissible primitive form has l1 norm <= 4 and entries <= 3.
    for (int code = 0; code < 7*7*7*7*7; ++code) {
        int rest = code;
        Integer cost = 0;
        Row word{};
        for (int i = 0; i < 5; ++i) {
            word[i] = rest%7-3;
            rest /= 7;
            cost += std::abs(word[i])*sources[i];
        }
        if (cost <= 8191 && word > Row{} && divisor(word) == 1)
            result.push_back(word);
    }
    assert(result.size() == 225);
    return result;
}

inline std::set<Plane> positive_planes(const std::vector<Row>& forms, int omit = -1) {
    assert(omit >= -1 && omit < 5);
    std::set<Plane> result;
    for (const Row& a : forms) for (const Row& b : forms) {
        if (a >= b) continue;
        // Words on a projected box extend by zero on the deleted slot.
        if (omit >= 0 && (a[omit] || b[omit])) continue;
        std::set<Row> rays;
        for (int i = 0; i < 5; ++i) {
            if (i == omit) continue;
            if (!a[i] && !b[i]) {
                rays.clear();
                break;
            }
            // A positive two-plane has two nonnegative boundary rays,
            // each meeting at least one coordinate hyperplane.
            Row ray{};
            for (int j = 0; j < 5; ++j) ray[j] = a[i]*b[j]-b[i]*a[j];
            if (ray == Row{}) continue;
            ray = primitive(ray);
            if (*std::min_element(ray.begin(), ray.end()) >= 0) rays.insert(ray);
        }
        if (rays.size() == 2) result.insert({*rays.begin(), *rays.rbegin()});
    }
    if (omit < 0) assert(result.size() == 862);
    return result;
}

template<class Visit>
void lattice(Plane plane, Integer field, Visit visit) {
    // For primitive scaled rays U,V let g be the gcd of all two-row
    // minors. Cramer's rule gives kappa=(xU+yV)/g with x,y positive
    // integers. V is primitive and all minors vanish mod g, so
    // U=-cV mod g for a unique c. Integrality is exactly y=cx mod g.
    auto& [u,v] = plane;
    for (auto& ray : plane) {
        for (int i = 0; i < 5; ++i) ray[i] *= field-sources[i];
        ray = primitive(ray);
    }
    Integer left = std::accumulate(u.begin(), u.end(), Integer(0));
    Integer right = std::accumulate(v.begin(), v.end(), Integer(0));
    if (left < right) {
        std::swap(u,v);
        std::swap(left,right);
    }
    Integer g = 0;
    for (int i = 0; i < 5; ++i) for (int j = 0; j < i; ++j)
        g = std::gcd(g, u[i]*v[j]-u[j]*v[i]);
    // The six fields attain 40 on the full box and 80 on projections.
    assert(g > 0 && g <= 80);
    Integer c = 0;
    for (; c < g; ++c) {
        int i = 0;
        while (i < 5 && (u[i]+c*v[i])%g == 0) ++i;
        if (i == 5) break;
    }
    assert(c < g);
    for (Integer x = 1; left*x < limit*g; ++x) {
        Integer first = c*x%g;
        if (!first) first = g;
        for (Integer y = first; left*x+right*y <= limit*g; y += g) {
            Row kappa{};
            for (int i = 0; i < 5; ++i) kappa[i] = (x*u[i]+y*v[i])/g;
            visit(kappa);
        }
    }
}

inline Integer minor(const Row& a, const Row& b, const Row& c, int i, int j, int k) {
    return a[i]*(b[j]*c[k]-b[k]*c[j])-a[j]*(b[i]*c[k]-b[k]*c[i])
           +a[k]*(b[i]*c[j]-b[j]*c[i]);
}

inline std::vector<Row> normals(const std::vector<Row>& forms, int omit) {
    // Projecting the box gives exactly the allowed words with the
    // omitted slot set to zero, up to primitive rescaling. Rank below
    // three can be extended by units in the four retained coordinates.
    std::vector<Row> rows;
    for (const Row& a : forms) if (!a[omit]) rows.push_back(a);
    std::array<int,4> slots{};
    int count = 0;
    for (int i = 0; i < 5; ++i) if (i != omit) slots[count++] = i;
    const auto [i,j,k,l] = slots;
    std::set<Row> result;
    for (const Row& a : rows) for (const Row& b : rows) {
        if (a >= b) continue;
        for (const Row& c : rows) {
            if (b >= c) continue;
            Row h{};
            h[i] = minor(a,b,c,j,k,l);
            h[j] = -minor(a,b,c,i,k,l);
            h[k] = minor(a,b,c,i,j,l);
            h[l] = -minor(a,b,c,i,j,k);
            if (h != Row{} && *std::min_element(h.begin(), h.end()) < 0
                           && *std::max_element(h.begin(), h.end()) > 0)
                result.insert(primitive(h));
        }
    }
    return {result.begin(), result.end()};
}

struct Projection {
    const std::vector<Row>* words = nullptr;
    Row private_part{};
    std::map<Row, std::vector<Row>> cache;

    void init(Integer field, int omit, const std::vector<Row>& all) {
        words = &all;
        for (int i = 0; i < 5; ++i) {
            Integer other = 1;
            for (int j = 0; j < 5; ++j)
                if (j != i && j != omit) other = std::lcm(other, field-sources[j]);
            Integer gap = field-sources[i];
            private_part[i] = i == omit ? 1 : gap/std::gcd(gap, other);
        }
    }

    const std::vector<Row>& candidates(const Row& kappa) {
        // In sum h_i*kappa_i/d_i=0, the denominator part unique to i
        // must divide h_i*kappa_i. Cache the resulting short lists.
        Row need{};
        for (int i = 0; i < 5; ++i)
            need[i] = private_part[i]/std::gcd(private_part[i], kappa[i]);
        auto [it, inserted] = cache.try_emplace(need);
        if (inserted) for (const Row& h : *words) {
            int i = 0;
            while (i < 5 && h[i]%need[i] == 0) ++i;
            if (i == 5) it->second.push_back(h);
        }
        return it->second;
    }
};

inline bool rank_three(const std::vector<Row>& forms, const Row& h, const Row& k) {
    // Distinct primitive forms in our list are pairwise independent.
    Row a{}, b{};
    for (const Row& c : forms) {
        if (dot(c,h) || dot(c,k)) continue;
        if (a == Row{}) a = c;
        else if (b == Row{}) b = c;
        else for (int i = 0; i < 5; ++i) for (int j = 0; j < i; ++j)
            for (int l = 0; l < j; ++l) if (minor(a,b,c,i,j,l)) return true;
    }
    return false;
}

struct Destination {
    Row scale{};
    std::array<Projection,5> tests;
    Integer projected = 0;
    Integer exact = 0;

    void init(Integer field, const std::array<std::vector<Row>,5>& lists) {
        Integer common = 1;
        for (Integer p : sources) common = std::lcm(common, field-p);
        for (int i = 0; i < 5; ++i) {
            scale[i] = common/(field-sources[i]);
            // The first field gains a large private part by dropping
            // the last slot. For all others drop the first slot first.
            int omit = field == fields[0] ? 4-i : i;
            tests[i].init(field, omit, lists[omit]);
        }
    }

    bool cheap(const Row& kappa, const std::vector<Row>& forms) {
        // Clearing the five denominators uses at most 95^5. Even a dot
        // with five coefficients of magnitude 30 stays within int64.
        static_assert(5LL*30*limit*95*95*95*95*95 < INT64_MAX);
        Row target{};
        for (int i = 0; i < 5; ++i) target[i] = scale[i]*kappa[i];
        std::vector<Row> hits;
        for (auto& test : tests) {
            bool found = false;
            for (const Row& h : test.candidates(kappa)) if (dot(target,h) == 0) {
                found = true;
                hits.push_back(h);
            }
            if (!found) return false;
        }
        ++projected;
        // The true three-space supplies a normal zero at each omitted
        // slot. These cannot all be proportional. Conversely two distinct
        // primitive normals define a three-space containing the target.
        for (const Row& h : hits) for (const Row& k : hits)
            if (h < k && rank_three(forms,h,k)) {
                ++exact;
                return true;
            }
        return false;
    }
};
} // namespace bridge
