// Test one unit-weight sum and one pair packed before the prime-test reduction.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <set>
#include <vector>

#ifdef NDEBUG
#error Enable the finite checks.
#endif

namespace {
using Int = std::int64_t;

Int centered(Int x, Int q) {
    x %= q;
    if (x < 0) x += q;
    return x > q/2 ? x-q : x;
}

Int power(Int x, Int k, Int q) {
    Int result = 1;
    while (k) {
        if (k & 1) result = result*x % q;
        x = x*x % q;
        k >>= 1;
    }
    return result;
}

// All 0 <= h <= last with |a*h - k*q| <= radius for some integer k.
// For each possible k, the numerator k*q must itself be within radius
// of a multiple of a. Recurse with the smaller modulus and clip the ends.
std::vector<Int> near(Int q, Int a, Int last, Int radius) {
    a = std::abs(centered(a,q));
    std::vector<Int> out;
    if (!a || 2*radius >= q || !last) {
        for (Int h = 0; h <= last; ++h) out.push_back(h);
        return out;
    }
    const Int end = (a*last+radius)/q;
    for (Int k : near(a,q,end,radius)) {
        const Int lo = std::max<Int>(0,(k*q-radius+a-1)/a);
        const Int hi = std::min(last,(k*q+radius)/a);
        for (Int h = lo; h <= hi; ++h) out.push_back(h);
    }
    return out;
}

struct Search {
    Int q, base, low, high;

    std::array<Int,4> targets(Int m) const {
        std::array<Int,4> z{};
        for (Int& t : z) {
            t = std::abs(centered(m,q));
            m = m*base % q;
        }
        std::sort(z.rbegin(),z.rend());
        assert(z[0] > low);
        return z;
    }

    bool covers(Int inverse, Int z) const {
        // Walk over all possible low digits without dividing inside the loop.
        Int residue = inverse*(z+low) % q;
        for (Int i = 0; i <= 2*low; ++i) {
            if (residue <= high || residue >= q-high) return true;
            residue -= inverse;
            if (residue < 0) residue += q;
        }
        return false;
    }

    std::set<Int> weights(Int m) const {
        const auto z = targets(m);
        std::set<Int> values;
        for (Int l = -low; l <= low; ++l) {
            const Int factor = power(z[0]-l,q-2,q);
            for (Int b = -low; b <= low; ++b) {
                const Int ratio = (z[1]-b)*factor % q;
                for (Int h : near(q,ratio,high,high)) {
                    if (!h) continue;
                    // By reflection one can choose h positive and later retain
                    // one representative of the pair of inverse weights.
                    const Int inverse = std::abs(centered(h*factor,q));
                    if (covers(inverse,z[2]) && covers(inverse,z[3])) values.insert(inverse);
                }
            }
        }
        return values;
    }

    bool direct(Int w, Int z) const {
        for (Int h = -high; h <= high; ++h)
            if (std::abs(centered(z-w*h,q)) <= low) return true;
        return false;
    }
};

void controls() {
    int checks = 0, accepted = 0, rejected = 0;
    for (Int q = 1; q <= 65; ++q) {
        for (Int a = 0; a < q; ++a) {
            for (Int radius = 0; radius <= q/2+1; ++radius) {
                std::vector<Int> expected;
                for (Int h = 0; h <= 2*q; ++h)
                    if (std::abs(centered(a*h,q)) <= radius) expected.push_back(h);
                assert(expected == near(q,a,2*q,radius));
                ++checks;
            }
        }
    }
    for (Int q : {97, 193, 257, 401}) {
        const Search search{q,4,2,10};
        for (Int m = 1; m <= q/2; ++m) {
            const auto z = search.targets(m);
            const auto actual = search.weights(m);
            std::set<Int> expected;
            for (Int w = 1; w <= q/2; ++w) {
                bool ok = std::all_of(z.begin(),z.end(),[&](Int t){return search.direct(w,t);});
                if (ok) expected.insert(std::abs(centered(power(w,q-2,q),q)));
            }
            assert(actual == expected);
            accepted += !actual.empty();
            rejected += actual.empty();
        }
    }
    assert(accepted && rejected);
    std::cout << "Intervals " << checks << " supports " << accepted << ' ' << rejected << '\n';
}

void census(Int q, Int rho) {
    const Search search{q,256,128,32896};
    assert(power(rho,8,q) == q-1);
    std::set<Int> used;
    std::cout << q;
    for (Int e = 0; e < 8; ++e) {
        const Int m = power(rho,e,q);
        const auto values = search.weights(m);
        const auto z = search.targets(m);
        for (Int inverse : values) {
            const Int w = power(inverse,q-2,q);
            for (Int t : z) assert(search.direct(w,t));
            // A repeated inverse would supply a pair of different powers.
            assert(used.insert(inverse).second);
        }
        std::cout << ' ' << values.size();
    }
    std::cout << '\n';
}
} // namespace

int main() {
    controls();
    Int q, rho;
    while (std::cin >> q >> rho) census(q,rho);
}
