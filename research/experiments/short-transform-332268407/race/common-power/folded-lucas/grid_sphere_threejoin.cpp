// Reduced ternary sphere: a product join followed by native FLINT prime checks.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <vector>

namespace {
using Integer = std::int64_t;
struct Triple {
    Integer x, t, y;
};

Integer dot(Triple row, Triple v) {
    return row.x*v.x + row.t*v.t + row.y*v.y;
}

// Always keep the outgoing t congruent to 1 modulo three.
std::array<Triple, 3> next(Triple p) {
    const auto [x,t,y] = p;
    return {{{4*t-x, -2*x-t, 3*y},
             {x-4*y, 2*x+y, 3*t},
             {x+4*y, 2*x-y, -3*t}}};
}

std::array<Triple, 3> pull(Triple l) {
    const auto [a,b,c] = l;
    return {{{-a-2*b, 4*a-b, 3*c},
             {a+2*b, 3*c, b-4*a},
             {a+2*b, -3*c, 4*a-b}}};
}

template<class Step>
void tree(Triple start, int depth, Step step, std::vector<Triple>& result) {
    if (depth == 0) {
        result.push_back(start);
        return;
    }
    for (auto child : step(start)) tree(child, depth-1, step, result);
}

struct Matrix {
    Triple x, t, y;  // columns
    Triple apply(Triple v) const {
        return {v.x*x.x + v.t*t.x + v.y*y.x,
                v.x*x.t + v.t*t.t + v.y*y.t,
                v.x*x.y + v.t*t.y + v.y*y.y};
    }
};

template<class Visit>
void middles(const Matrix& m, int depth, const Visit& visit) {
    if (depth == 0) {
        visit(m);
        return;
    }
    auto x = next(m.x), t = next(m.t), y = next(m.y);
    for (int i=0; i<3; ++i) middles({x[i], t[i], y[i]}, depth-1, visit);
}

Integer residue(Integer value, Integer q) {
    Integer result = value % q;
    return result < 0 ? result+q : result;
}

Integer power3(int n) {
    Integer value = 1;
    while (n-- > 0) value *= 3;
    return value;
}

// The number of steps is 3*c. The readout includes both physical signs
// by requiring t=1 mod 3 and using the corresponding signed odd root.
Integer join(int c, Integer root, Integer modulus, int limit, int* counts) {
    const int n = static_cast<int>(power3(c));
    const Integer q = 3*n;
    std::vector<Triple> prefix, suffix, mapped(n);
    tree({5,1,3}, c, next, prefix);
    tree({0,1,0}, c, pull, suffix);
    std::vector<int> inverse(q), head(q), link(n);
    // Enumerate all n units congruent to 1 mod 3 by powers of four.
    Integer value = 1, wanted = residue(root,q);
    const Integer fourth = (1 + (q%4 == 1 ? 3 : 1)*q)/4;
    for (int i=0; i<n; ++i) {
        inverse[value] = static_cast<int>(wanted);
        value = 4*value % q;
        wanted = fourth*wanted % q;
    }
    assert(value == 1);
    Integer pairs = 0;
    middles({{1,0,0},{0,1,0},{0,0,1}}, c, [&](const Matrix& m) {
        Triple reference = m.apply({-1,1,0});
        std::fill(head.begin(), head.end(), -1);
        for (int i=0; i<n; ++i) {
            mapped[i] = m.apply(prefix[i]);
            Integer key = residue(mapped[i].t, q);
            link[i] = head[key];
            head[key] = i;
        }
        for (Triple l : suffix) {
            Integer right = residue(dot(l, reference), q);
            Integer key = residue(reference.t*inverse[right], q);
            for (int i=head[key]; i!=-1; i=link[i]) {
                ++pairs;
                Integer z = dot(l, mapped[i]);
                if ((z-root)%modulus) continue;
                Integer j = (z-root)/(2*modulus);
                assert(-limit <= j && j <= limit && root + 2*modulus*j == z);
                ++counts[j+limit];
            }
        }
    });
    return pairs;
}
}  // namespace

using PrimeTest = int (*)(unsigned long);

// At k<=19 both M and every positive N fit a signed 64-bit integer.
// Use the same FLINT n_is_prime entry point and output format in both arms.
extern "C" std::int64_t candidates(int c, int depth, std::int64_t root,
                                    int limit, int* counts, std::uint8_t* flags,
                                    PrimeTest prime, bool screen) {
    const int k = 3*c+1;
    assert(1 <= c && c <= 6 && c+1 <= depth && depth <= k+1);
    const Integer modulus = power3(depth), scale = power3(k);
    assert(residue(root,3) == 1 && root%2 != 0 && std::abs(root)<modulus);
    const Integer total = 5*scale*scale;
    std::fill_n(flags, 2*limit+1, 0);
    Integer pairs = 0;
    if (screen) {
        std::fill_n(counts, 2*limit+1, 0);
        pairs = join(c, root, modulus, limit, counts);
    }
    for (int j=-limit; j<=limit; ++j) {
        if (screen && !(counts[j+limit]&1)) continue;
        Integer t = std::abs(root+2*modulus*j);
        if (t%5 == 0 || 3*t > 5*scale) continue;
        Integer value = total-2*t*t;
        if (value > 0) flags[j+limit] = prime(value);
    }
    return pairs;
}
