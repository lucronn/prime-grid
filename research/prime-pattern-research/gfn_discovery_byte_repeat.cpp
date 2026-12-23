// Repeated or omitted slots in a (1,B,W,BW) reconstruction of the staged inverse.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <iostream>
#include <numeric>
#include <set>
#include <utility>
#include <vector>

#ifdef NDEBUG
#error Enable the direct controls.
#endif

namespace {
using Int = std::int64_t;
using List = std::vector<Int>;

Int mod(Int n, Int q) {
    const Int r = n % q;
    return r < 0 ? r+q : r;
}

Int center(Int n, Int q) {
    return mod(n+q/2,q)-q/2;
}

Int power(Int x, Int e, Int q) {
    Int r = 1;
    for (; e; e >>= 1, x = x*x % q)
        if (e & 1) r = r*x % q;
    return r;
}

Int inverse(Int a, Int modulus) {
    if (modulus == 1) return 0;
    Int x = 1, y = 0, b = modulus;
    while (b) {
        const Int quotient = a/b;
        a -= quotient*b;
        x -= quotient*y;
        std::swap(a,b);
        std::swap(x,y);
    }
    assert(a == 1);
    return mod(x,modulus);
}

// Translate a*x + b*y + c*z = target into the deficit below the
// maximum, so the three new digits range from 0 to 2*radius.
// Bounded nonnegative solutions of b*y+c*z = deficit-a*x have y in
// one residue class. Advance that class along all admissible x.
class Triple {
    Int radius, peak, a, b, c;
    Int g = 1, common = 1, dx = 1, dy = 1, invX = 0, invY = 0, decrement = 0;
public:
    Triple(Int r, Int u, Int v, Int w) : radius(r), peak(r*(u+v+w)) {
        a = std::max({u,v,w});
        b = std::min({u,v,w});
        c = u+v+w-a-b;
        assert(a > 0 && b >= 0);
        if (!c) return;
        g = std::gcd(b,c);
        common = std::gcd(a,g);
        dx = g/common;
        dy = c/g;
        invX = inverse(a/common,dx);
        invY = inverse(b/g,dy);
        decrement = (a/common)*invY % dy;
    }

    bool covers(Int target) const {
        assert(target >= 0);
        if (target > peak) return false;
        if (!c) return target % a == 0;
        const Int deficit = peak-target;
        if (deficit % common) return false;
        const Int first = (deficit/common)*invX % dx;
        const Int width = 2*radius;
        Int residual = deficit-a*first;
        if (first > width || residual < 0) return false;
        Int y = (residual/g)*invY % dy;
        for (Int x = first; x <= width && residual >= 0; x += dx, residual -= a*dx) {
            if (y <= width && b*y <= residual) {
                const Int needed = residual-b*y-width*c;
                if (needed <= 0) return true;
                if (b) {
                    const Int stride = b*dy;
                    const Int steps = (needed+stride-1)/stride;
                    if (y+steps*dy <= width && b*y+stride*steps <= residual) return true;
                }
            }
            y -= decrement;
            if (y < 0) y += dy;
        }
        return false;
    }
};

// Normalize to (p, a+U, b+B*U) or, for a repeated high pair,
// (1,B,U). Independent digit signs can be reversed freely.
struct Shape {
    Int p, a, b;
    bool high;
    Int scale; // U = scale * W

    static Shape make(Int base, int i, int j, Int sign) {
        if (i == j) { // Omit slot i.
            if (i < 2) return {i == 0 ? base : 1,0,0,false,1};
            return {1,0,0,true,i == 2 ? base : 1};
        }
        if (i == 2) return {1,0,0,true,1+sign*base};
        if (j == 1) return {base+sign,0,0,false,1};
        const Int low = i == 0 ? 1 : base;
        return {base/low, j == 2 ? low : 0, j == 3 ? low : 0, false, sign};
    }
};

struct Stats {
    Int anchors = 0, triples = 0, first = 0;
};

Int radiusFor(Int q) {
    const Int volume = 6*q*q;
    Int lo = 0, hi = 2000000;
    assert(hi*hi*hi > volume);
    while (hi-lo > 1) {
        const Int mid = (hi+lo)/2;
        if (mid*mid*mid <= volume) lo = mid;
        else hi = mid;
    }
    return lo;
}

// The first coordinate u is the centered image of p times the
// projection multiplier. Fix its sign positive. For non-high pairs
// the other two projections satisfy w-Bv = center((b-Ba)u/p).
std::set<Int> candidates(Int q, Int base, const List& targets, Shape shape, Stats& stats) {
    const Int radius = base/2, bound = radiusFor(q);
    assert(2*(base+1)*bound < q);
    const Int inverseP = inverse(shape.p,q);
    const Int slope = mod((shape.b-base*shape.a)*inverseP,q);
    List coefficients, images(targets.size());
    for (Int t : targets) coefficients.push_back(t*inverseP % q);
    std::set<Int> answers;
    const Int last = shape.high ? bound/(base+1) : bound;
    for (Int u = 1; u <= last; ++u) {
        bool possible = true;
        for (std::size_t j = 0; j < targets.size(); ++j) {
            images[j] = std::abs(center(u*coefficients[j],q));
            if (images[j] > bound*radius) {
                possible = false;
                break;
            }
        }
        if (!possible) continue;
        ++stats.anchors;
        std::sort(images.begin(),images.end(),std::greater<Int>());
        const Int minimum = (images.front()+radius-1)/radius;
        auto test = [&](Int v, Int w) {
            const Int total = u+std::abs(v)+std::abs(w);
            if (total < minimum || total > bound) return;
            ++stats.triples;
            const Triple triple(radius,u,std::abs(v),std::abs(w));
            if (!triple.covers(images.front())) return;
            ++stats.first;
            for (std::size_t j = 1; j < images.size(); ++j)
                if (!triple.covers(images[j])) return;
            const Int lambda = u*inverseP % q;
            const Int adjusted = shape.high ? w : v-shape.a*lambda;
            const Int weight = mod(mod(adjusted,q)*inverse(mod(shape.scale*lambda,q),q),q);
            answers.insert(weight);
            if (shape.high) answers.insert(mod(-weight,q));
        };
        if (shape.high) {
            // Both signs of w give the same feasibility test.
            const Int fixed = (base+1)*u;
            for (Int w = std::max<Int>(0,minimum-fixed); w <= bound-fixed; ++w)
                test(base*u,w);
        } else {
            const Int offset = center(u*slope,q);
            const Int room = bound-u;
            // |Bv+offset| <= room. Integer division below rounds outwards
            // when the numerator is negative. The total test clips exactly.
            const Int low = std::max(-room,(-room-offset)/base-1);
            const Int high = std::min(room,(room-offset)/base+1);
            for (Int v = low; v <= high; ++v) test(v,base*v+offset);
        }
    }
    return answers;
}

void controls() {
    Int bounded = 0;
    for (Int a = 1; a <= 12; ++a) for (Int b = 0; b <= a; ++b)
        for (Int c = 0; c <= a; ++c) {
            const Triple triple(2,a,b,c);
            std::set<Int> sums;
            for (Int x = -2; x <= 2; ++x) for (Int y = -2; y <= 2; ++y)
                for (Int z = -2; z <= 2; ++z) sums.insert(a*x+b*y+c*z);
            for (Int t = 0; t <= 2*(a+b+c)+1; ++t) {
                assert(triple.covers(t) == bool(sums.count(t)));
                ++bounded;
            }
        }

    constexpr Int q = 12289, base = 4;
    Int accepted = 0, rejected = 0;
    for (int i = 0; i < 4; ++i) for (int j = i; j < 4; ++j) for (Int sign : {-1,1}) {
        if (i == j && sign < 0) continue;
        const Shape shape = Shape::make(base,i,j,sign);
        auto direct = [&](Int w, Int x, Int y, Int z) {
            std::array<Int,4> digits{};
            const std::array<Int,3> free = {x,y,z};
            int next = 0;
            if (i != j) {
                digits[i] = free[next++];
                digits[j] = sign*x;
            }
            for (int k = 0; k < 4; ++k)
                if (k != i && k != j) digits[k] = free[next++];
            return mod(digits[0]+base*digits[1]+w*(digits[2]+base*digits[3]),q);
        };
        const List planted = {direct(2017,2,-2,1),direct(2017,-2,0,2),direct(2017,0,1,-2)};
        const std::array<List,3> samples = {planted, List{0,1,4}, List{71,115,352,2402}};
        std::array<std::set<Int>,3> expected;
        std::vector<Int> seen(q,-1);
        for (Int w = 0; w < q; ++w) {
            for (Int x = -2; x <= 2; ++x) for (Int y = -2; y <= 2; ++y)
                for (Int z = -2; z <= 2; ++z) seen[direct(w,x,y,z)] = w;
            for (int k = 0; k < 3; ++k)
                if (std::all_of(samples[k].begin(),samples[k].end(),[&](Int t){return seen[t] == w;}))
                    expected[k].insert(w);
        }
        assert(expected[0].count(2017));
        for (int k = 0; k < 3; ++k) {
            Stats stats;
            assert(candidates(q,base,samples[k],shape,stats) == expected[k]);
            if (expected[k].empty()) ++rejected;
            else ++accepted;
        }
    }
    assert(accepted && rejected);
    std::cout << "integer checks " << bounded << ", positive and empty weight sets "
              << accepted << ' ' << rejected << '\n';
}

void census(Int q) {
    for (Int d = 3; d*d <= q; d += 2) assert(q % d);
    Int seed = 2;
    while (power(seed,(q-1)/2,q) != q-1) ++seed;
    const Int rho = power(seed,(q-1)/16,q);
    assert(power(rho,8,q) == q-1);
    // Fold signs and duplicate powers from all eight physical inverse rows.
    const std::array<List,4> profiles = {List{5,6,0}, List{1,2,4}, List{3,6,7,0}, List{2,3,4,7}};
    const std::array<Shape,9> shapes = {
        Shape::make(256,0,0,1), Shape::make(256,1,1,1),
        Shape::make(256,0,1,1), Shape::make(256,0,1,-1), Shape::make(256,2,3,1),
        Shape::make(256,0,2,1), Shape::make(256,0,3,1),
        Shape::make(256,1,2,1), Shape::make(256,1,3,1)
    };
    Stats stats;
    Int survivors = 0;
    for (const List& profile : profiles) {
        List targets;
        for (Int exponent : profile) {
            Int value = power(rho,exponent,q);
            for (int j = 0; j < 4; ++j) {
                targets.push_back(value);
                value = value*256 % q;
            }
        }
        for (const Shape& shape : shapes) {
            const auto weights = candidates(q,256,targets,shape,stats);
            survivors += weights.size();
            for (Int w : weights)
                std::cout << "Witness q,p,a,b,high,first exponent,W " << q << ' ' << shape.p
                          << ' ' << shape.a << ' ' << shape.b << ' ' << shape.high
                          << ' ' << profile.front() << ' ' << w << '\n';
        }
    }
    std::cout << q << ' ' << rho << ' ' << radiusFor(q) << ' ' << stats.anchors
              << ' ' << stats.triples << ' ' << stats.first << ' ' << survivors << '\n';
}
} // namespace

int main() {
    controls();
    std::cout << "q rho radius anchors triples first survivors\n";
    for (Int k : {2105,2102,2097,2090,2084,2081}) census(1+524288*k);
}
