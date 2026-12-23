// Construct 13 distinct primes matching all three sums, changing every entry.
// Offsets in this file are in units of 6 about the common mean.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <vector>

#ifdef NDEBUG
#error Enable assertions
#endif

using Number = int64_t;
constexpr int center = 15113803;
constexpr int step = 5005;
constexpr int bound = 6*step;
using Core = std::array<int, 5>;
using Line = std::array<int, 13>;

bool prime(int n) {
    for (int i = 2; i*i <= n; ++i)
        if (n%i == 0) return false;
    return n > 1;
}

struct Pair {
    int a, b;
};
struct Candidate {
    int radius;
    Line line;
    bool operator<(const Candidate& b) const {
        if (radius != b.radius) return radius < b.radius;
        return line < b.line;
    }
};

struct Design {
    std::set<int> points;
    std::map<int,std::vector<Pair>> pairs;
    std::vector<Candidate> candidates;
    int shapes = 0, cores = 0, in_rows = 0;

    Design() {
        for (int i = -bound; i <= bound; ++i)
            if (i % step && prime(center+6*i)) points.insert(i);
        std::vector<int> distances;
        for (int i : points)
            if (i > 0 && points.count(-i)) distances.push_back(i);
        for (int a : distances)
            for (int b : distances)
                if (a < b) pairs[a*a+b*b].push_back({a,b});
        std::cerr << "Points " << points.size() << " opposite pairs " << distances.size() << '\n';
    }

    void fill(const Core& core) {
        ++cores;
        Number residual = 182LL*step*step;
        for (int x : core) residual -= x*x;
        if (residual <= 0) return;
        assert(residual % 2 == 0);
        int target = int(residual/2);
        auto left = pairs.begin();
        auto right = pairs.rbegin();
        while (left->first < right->first) {
            Number sum = Number(left->first)+right->first;
            if (sum < target) {
                ++left;
                continue;
            }
            if (sum > target) {
                ++right;
                continue;
            }
            for (auto [a,b] : left->second)
                for (auto [c,d] : right->second) {
                    if (b >= c) continue;
                    Line line = {-a, a, -b, b, -c, c, -d, d};
                    std::copy(core.begin(), core.end(), line.begin()+8);
                    std::sort(line.begin(), line.end());
                    if (std::adjacent_find(line.begin(), line.end()) != line.end()) continue;
                    int radius = 0;
                    for (int i = 0; i < 13; ++i)
                        radius = std::max(radius, std::abs(line[i]-(i-6)*step));
                    candidates.push_back({radius, line});
                    if (2*radius < step) ++in_rows;
                }
            ++left;
            ++right;
        }
    }

    void extend(Core base) {
        ++shapes;
        int limit = bound/std::max(-base.front(), base.back());
        for (int t = -limit; t <= limit; ++t) {
            Core values{};
            bool ok = true;
            for (int i = 0; i < 5; ++i) {
                values[i] = t*base[i];
                if (!points.count(values[i])) {
                    ok = false;
                    break;
                }
            }
            if (ok) fill(values);
        }
    }

    void enumerate(int limit) {
        for (Number a = 1; a < limit; ++a)
            for (Number b = a+1; b < limit; ++b) {
                Number v = a*b*(a+b);
                for (Number c = b+1; c <= limit; ++c) {
                    Number s = a+b+c;
                    if (v % s) continue;
                    Number product = (a+b)*(a+c)*(b+c)/s;
                    Number disc = s*s-4*product;
                    if (disc <= 0) continue;
                    Number root = Number(std::sqrt(double(disc)));
                    if (root*root != disc || (s-root)%2) continue;
                    Number d = (s-root)/2, e = s-d;
                    if (d <= 0 || e > limit || std::gcd(std::gcd(a,b),c) != 1) continue;
                    assert(a*a*a+b*b*b+c*c*c == d*d*d+e*e*e);
                    extend({-int(c),-int(b),-int(a),int(d),int(e)});
                }
            }
    }

    void write() {
        std::sort(candidates.begin(), candidates.end());
        std::cerr << "Shapes " << shapes << " prime cores " << cores << " candidates "
                  << candidates.size() << " inside rows " << in_rows << '\n';
        for (const Candidate& result : candidates) {
            std::cout << result.radius*6;
            for (int y : result.line) std::cout << ' ' << center+6*y;
            std::cout << '\n';
        }
    }
};

int main(int argc, char** argv) {
    if (argc != 2) return 1;
    int limit = std::stoi(argv[1]);
    assert(limit >= 9 && limit <= 2048);
    Design design;
    design.enumerate(limit);
    design.write();
}
