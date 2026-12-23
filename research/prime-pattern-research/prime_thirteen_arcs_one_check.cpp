// Independent one-anchor census on the saved line. Use --free for the
// separate search for complete paths with no fixed positions.
// clang++ -std=c++17 -O3 -Wall -Wextra prime_thirteen_arcs_one_check.cpp
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <string_view>
#include <vector>

#ifdef NDEBUG
#error Keep assertions enabled
#endif

namespace {
constexpr int start = 14933623, step = 30030, radius = (step-1)/2;
constexpr int rows = 13, duplicate = 16;
using Byte = std::uint8_t;
using Histogram = std::array<long long, rows+1>;
using Table = std::array<std::array<Byte, 2*radius+1>, rows>;

int divisor(int n) {
    assert(n > 1);
    if (n%2 == 0) return 2;
    for (int d = 3; d*d <= n; d += 2)
        if (n%d == 0) return d;
    return 0;
}

int original(int i) { return start+step*i; }

// With row u fixed and t=i-u, every integral sequence of second
// difference d=2a+s has offset t*(a*t+b)+s*t*(t+1)/2, s in {0,1}.
// For fixed t,s precompute the row as a function of k=b+a*t.
struct Strip {
    int t, lo, hi;
    std::vector<Byte> marks;

    Strip(int distance, int s, const Byte *prime) : t(distance) {
        int limit = 2*radius/std::abs(t);
        int shift = s*(t+1);
        // |2k+shift| <= limit. Both numerators are nonnegative.
        lo = -((limit+shift)/2);
        hi = (limit-shift)/2;
        marks.reserve(hi-lo+1);
        for (int k = lo; k <= hi; ++k) {
            int offset = t*k+s*t*(t+1)/2;
            assert(std::abs(offset) <= radius);
            // A second zero tags the score. There can be at most one
            // such extra zero since d != 0, so this fits in a byte.
            marks.push_back(prime[radius+offset]+duplicate*(offset == 0));
        }
    }
};

struct Path {
    int u, a, b, s;
    int offset(int i) const {
        int t = i-u;
        return t*(a*t+b)+s*t*(t+1)/2;
    }
    int excursion() const {
        int r = 0;
        for (int i = 0; i < rows; ++i) r = std::max(r, std::abs(offset(i)));
        return r;
    }
    void verify(int best) const {
        int hits = 0, diff = 2*a+s;
        assert(diff && excursion() <= radius);
        std::cout << "Anchor, second difference, twice linear coefficient "
                  << u+1 << ' ' << diff << ' ' << 2*b+s << '\n';
        std::array<int, rows> values{};
        for (int i = 0; i < rows; ++i) {
            assert((offset(i) == 0) == (i == u));
            int n = values[i] = original(i)+offset(i);
            if (i >= 2) assert(n-2*values[i-1]+values[i-2] == diff);
            int factor = divisor(n);
            hits += factor == 0;
            std::cout << i+1 << ' ' << offset(i) << ' ' << n << ' ' << factor << '\n';
        }
        assert(hits == best);
    }
};

struct Record {
    int best = 0, distance = radius+1;
    long long count = 0;
    std::vector<Path> ties;

    void offer(int score, Path path) {
        if (score < best) return;
        if (score > best) {
            best = score;
            count = 0;
            distance = radius+1;
        }
        ++count;
        int r = path.excursion();
        if (r < distance) {
            distance = r;
            ties.clear();
        }
        if (r == distance) ties.push_back(path);
    }
};

void one_anchor(const Table& prime) {
    // offset(12)-2*offset(6)+offset(0) = 36*d.
    constexpr int max_diff = 4*radius/36;
    Histogram one{}, twice{};
    Record overall;
    std::cout << "Anchor, score, count, radius, ties\n";
    for (int u = 0; u < rows; ++u) {
        Record local;
        for (int s : {0, 1}) {
            std::vector<Strip> strips;
            for (int i = 0; i < rows; ++i)
                if (i != u) strips.emplace_back(i-u, s, prime[i].data());
            std::array<Byte, 2*radius+1> scores;
            for (int a = -((max_diff+s)/2); a <= (max_diff-s)/2; ++a) {
                if (2*a+s == 0) continue;
                int lo = strips[0].lo-a*strips[0].t;
                int hi = strips[0].hi-a*strips[0].t;
                for (const auto& strip : strips) {
                    lo = std::max(lo, strip.lo-a*strip.t);
                    hi = std::min(hi, strip.hi-a*strip.t);
                }
                if (lo > hi) continue;
                int size = hi-lo+1;
                assert(size <= int(scores.size()));
                std::fill_n(scores.begin(), size, 1);
                for (const auto& strip : strips) {
                    int first = lo+a*strip.t-strip.lo;
                    assert(first >= 0 && first+size <= int(strip.marks.size()));
                    const Byte *slice = strip.marks.data()+first;
                    for (int j = 0; j < size; ++j) scores[j] += slice[j];
                }
                for (int j = 0; j < size; ++j) {
                    int score = scores[j];
                    if (score >= duplicate) {
                        ++twice[score-duplicate];
                        continue;
                    }
                    ++one[score];
                    Path path{u, a, lo+j, s};
                    local.offer(score, path);
                    overall.offer(score, path);
                }
            }
        }
        std::cout << u+1 << ' ' << local.best << ' ' << local.count << ' '
                  << local.distance << ' ' << local.ties.size() << '\n';
    }
    std::cout << "Score, one anchor, two anchors\n";
    long long single = 0, pairs = 0;
    for (int k = 0; k <= rows; ++k) {
        assert(twice[k]%2 == 0);
        single += one[k];
        pairs += twice[k]/2;
        std::cout << k << ' ' << one[k] << ' ' << twice[k]/2 << '\n';
    }
    std::cout << "Total one, two " << single << ' ' << pairs
              << "\nBest, count, radius, ties " << overall.best << ' '
              << overall.count << ' ' << overall.distance << ' '
              << overall.ties.size() << '\n';
    for (const auto& path : overall.ties) path.verify(overall.best);
}

// Every displaced prime in these strips is odd. For t=i-7 in one-based
// rows the displacement is a*t^2+b*t+y. The three even displacements
// at -1,0,1 force a,b integral and a+b even, even when the initial
// family allows half-integral power-basis coefficients.
struct Arc {
    int a, b, y;
    int offset(int t) const { return (a*t+b)*t+y; }

    void verify(int distance) const {
        std::cout << "a b y " << a << ' ' << b << ' ' << y
                  << "\nRow, offset, value, gap, divisor\n";
        int previous = 0, gap = 0, peak = 0;
        for (int t = -7; t <= 7; ++t) {
            int r = offset(t);
            int n = original(t+6)+r;
            int factor = divisor(n);
            if (std::abs(t) <= 6) {
                assert(r && !factor);
                peak = std::max(peak, std::abs(r));
            }
            int next = t == -7 ? 0 : n-previous;
            if (t >= -5) assert(next-gap == 2*a);
            std::cout << t+7 << ' ' << r << ' ' << n << ' ' << next << ' ' << factor << '\n';
            previous = n;
            gap = next;
        }
        assert(peak == distance);
    }
};

struct Complete {
    int count = 0, distance = radius+1;
    std::vector<Arc> ties;

    void add(Arc path, int r) {
        ++count;
        if (r < distance) {
            distance = r;
            ties.clear();
        }
        if (r == distance) ties.push_back(path);
    }

    void report(const char *name) const {
        std::cout << name << " count, radius, ties " << count << ' ' << distance
                  << ' ' << ties.size() << '\n';
        for (const auto& path : ties) path.verify(distance);
    }
};

void no_anchor(Table& prime) {
    std::vector<int> left, right;
    std::array<std::vector<int>, 72> middle;
    // The strips do not overlap. Removing each row's zero excludes
    // exactly the thirteen original primes.
    for (auto& row : prime) row[radius] = 0;
    for (int r = -radius; r <= radius; r += 2) {
        if (prime[0][radius+r]) left.push_back(r);
        if (prime[6][radius+r]) middle[(r%72+72)%72].push_back(r);
        if (prime[12][radius+r]) right.push_back(r);
    }
    std::array<std::array<int, 3>, 2> counts{};
    Complete all, one_side;
    long long triples = 0;
    for (int x : left) {
        for (int z : right) {
            // With endpoint offsets x,z, z-x=12b and (x+z)/2=y+36a.
            // Since a=b mod 2, only one class of center offsets is viable.
            if ((z-x)%12) continue;
            int b = (z-x)/12, mean = (x+z)/2;
            int residue = ((mean-36*b)%72+72)%72;
            triples += middle[residue].size();
            for (int y : middle[residue]) {
                int a = (mean-y)/36;
                if (!a) continue;
                Arc path{a, b, y};
                auto hit = [&](int t) {
                    int r = path.offset(t);
                    return std::abs(r) <= radius && prime[t+6][radius+r];
                };
                if (!hit(-1) || !hit(1) || !hit(-2) || !hit(2) ||
                    !hit(-3) || !hit(3) || !hit(-4) || !hit(4) ||
                    !hit(-5) || !hit(5)) continue;
                assert(path.offset(-6) == x && path.offset(6) == z);
                int low = y, high = y;
                for (int t = -6; t <= 6; ++t) {
                    low = std::min(low, path.offset(t));
                    high = std::max(high, path.offset(t));
                }
                int r = std::max(-low, high);
                int side = high < 0 ? 0 : low > 0 ? 2 : 1;
                ++counts[a > 0][side];
                std::cout << "Curve " << a << ' ' << b << ' ' << y << '\n';
                all.add(path, r);
                if (side != 1) one_side.add(path, r);
            }
        }
    }
    std::cout << "Joined triples including straight paths " << triples
              << "\nCurvature, negative offsets, mixed, positive offsets\n";
    for (int sign : {0, 1}) {
        std::cout << (sign ? '+' : '-');
        for (int n : counts[sign]) std::cout << ' ' << n;
        std::cout << '\n';
    }
    all.report("All");
    one_side.report("One side");
}
}

int main(int argc, char **argv) {
    if (argc > 2 || (argc == 2 && std::string_view(argv[1]) != "--free")) {
        std::cerr << "Usage: " << argv[0] << " [--free]\n";
        return 1;
    }
    Table prime;
    for (int i = 0; i < rows; ++i) {
        for (int r = -radius; r <= radius; ++r)
            prime[i][r+radius] = divisor(original(i)+r) == 0;
        assert(prime[i][radius]);
    }
    if (argc == 2) no_anchor(prime);
    else one_anchor(prime);
}
