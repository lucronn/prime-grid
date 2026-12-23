// Exact two-chunk expansions in signed base-256 digits for the prime-test transform.
#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <vector>

namespace byte_expansion {
using Int = int64_t;
using Bytes = std::array<int, 4>;
constexpr int radix = 256, radius = 128, limit = radius*(radix+1);

inline Int floor_div(Int x, Int d) {
    return x < 0 ? -1-(-1-x)/d : x/d;
}

inline Int ceil_div(Int x, Int d) {
    return -floor_div(-x,d);
}

inline Int center(Int x, Int q) {
    x %= q;
    if (x < 0) x += q;
    return x > q/2 ? x-q : x;
}

// For q above 2*bound, list all x in [0,last] satisfying
// |a*x + c - k*q| <= bound. Search the possible k on the smaller modulus a.
inline void intervals(Int q, Int a, Int c, Int last, Int bound, std::vector<int>& out) {
    a = center(a,q);
    if (a < 0) {
        a = -a;
        c = -c;
    }
    c = center(c,q);
    if (!a || q <= 2*bound) {
        if (std::abs(c) <= bound)
            for (int x = 0; x <= last; ++x) out.push_back(x);
        return;
    }
    const Int first = ceil_div(c-bound,q);
    const Int end = floor_div(a*last+c+bound,q);
    if (first > end) return;
    auto append = [&](Int k) {
        const Int lo = std::max<Int>(0,ceil_div(k*q-c-bound,a));
        const Int hi = std::min(last,floor_div(k*q-c+bound,a));
        for (Int x = lo; x <= hi; ++x) out.push_back(int(x));
    };
    if (end-first <= 6 || a <= 2*bound) {
        for (Int k = first; k <= end; ++k) append(k);
    } else {
        std::vector<int> candidates;
        intervals(a,q,q*first-c,end-first,bound,candidates);
        for (int k : candidates) append(first+k);
    }
}

template <class Visit>
void digits(int value, Visit visit) {
    int lo = (value+radius+radix*radius)%radix-radius;
    for (; lo <= radius; lo += radix) {
        int hi = (value-lo)/radix;
        if (std::abs(hi) <= radius) visit(lo,hi);
    }
}

inline std::vector<Bytes> expansions(Int q, Int w, Int z) {
    std::vector<int> points;
    intervals(q,w,-w*limit-z,2*limit,limit,points);
    std::vector<Bytes> result;
    for (int x : points) {
        int h = x-limit;
        int l = int(center(z-w*h,q));
        assert(std::abs(l) <= limit);
        digits(l,[&](int a, int b) {
            digits(h,[&](int c, int d) { result.push_back({a,b,c,d}); });
        });
    }
    return result;
}
} // namespace byte_expansion
