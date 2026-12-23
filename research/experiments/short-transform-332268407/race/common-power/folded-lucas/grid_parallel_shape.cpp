// Sieve the Gaussian grid by two affine lines over each split prime.
#ifdef __APPLE__
#include <CommonCrypto/CommonDigest.h>
#else
#include <openssl/sha.h>
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <ctime>
#include <vector>

#ifdef NDEBUG
#error Enable the differential checks.
#endif

using Int = int64_t;
using Mask = std::vector<unsigned char>;
constexpr int side = 1024;
constexpr int limit = 2000000;
constexpr int scale = 166096406;

static Int residue(Int x, Int p) {
    Int r = x%p;
    return r < 0 ? r+p : r;
}

static Int power(Int a, Int exponent, Int p) {
    Int x = 1;
    while (exponent) {
        if (exponent & 1) x = x*a % p;
        a = a*a % p;
        exponent >>= 1;
    }
    return x;
}

struct Line {
    int p, slope, offset;
};

static std::vector<Line> split_lines(int m, int bound) {
    Mask prime(bound+1,1);
    std::vector<Line> lines;
    for (Int p = 2; p <= bound; ++p) {
        if (!prime[p]) continue;
        for (Int n = p*p; n <= bound; n += p) prime[n] = 0;
        if (p <= 3) continue;
        if (p%4 == 3 && p > 6*side-5) continue;
        Int tau = power(2,p-1-(m/2)%(p-1),p);
        Int inv6 = ((p%6 == 1 ? 5 : 1)*p+1)/6;
        if (p%4 == 3) {
            // Negative p tags a single grid of simultaneous x and y congruences.
            Int x = residue((-tau*tau-3)*inv6,p);
            Int y = p-inv6;
            lines.push_back({int(-p),int(x),int(y)});
            continue;
        }
        Int root = 1;
        for (Int a = 2; root*root%p != p-1; ++a) {
            assert(a < p);
            root = power(a,(p-1)/4,p);
        }
        for (int sign : {-1,1}) {
            Int slope = residue(sign*root*tau,p);
            Int offset = residue((slope-tau*tau-3)*inv6,p);
            lines.push_back({int(p),int(slope),int(offset)});
        }
    }
    return lines;
}

struct Sieve {
    Mask keep = Mask(side*side,1);
    struct Frame {
        Int p, a, b, height;
        bool reverse;
    };
    std::array<Frame,32> stack;
    unsigned long long points = 0, frames = 0;

    void emit(Int x, Int y, int depth) {
        if (stack[depth].reverse) y = stack[depth].height-1-y;
        while (depth > 0) {
            const auto& parent = stack[--depth];
            Int n = x+(y+1)*parent.p-parent.b;
            assert(n%parent.a == 0);
            y = n/parent.a;
            if (parent.reverse) y = parent.height-1-y;
        }
        assert(x >= 0 && x < side && y >= 0 && y < side);
        keep[side*x+y] = 0;
        ++points;
    }

    // Find x = a*y+b mod p in [0,side) x [0,height). Recurse on wrap index.
    void solve(Int p, Int a, Int b, Int height, int depth) {
        assert(p > side && a > 0 && a < p && depth < int(stack.size()));
        bool reverse = 2*a > p;
        if (reverse) {
            b = (b+a*(height-1))%p;
            a = p-a;
        }
        ++frames;
        stack[depth] = {p,a,b,height,reverse};
        for (Int x = b, y = 0; x < side && y < height; x += a, ++y)
            emit(x,y,depth);
        Int wraps = (a*(height-1)+b)/p;
        if (wraps == 0) return;
        if (a > side) {
            solve(a,residue(-p,a),residue(b-p,a),wraps,depth+1);
            return;
        }
        for (Int t = 1; t <= wraps; ++t) {
            Int d = t*p-b;
            Int y = (d+a-1)/a;
            for (Int x = a*y-d; x < side && y < height; x += a, ++y)
                emit(x,y,depth);
        }
    }

    void strike(const Line& line, bool fast) {
        Int p = line.p, a = line.slope, b = line.offset;
        if (p < 0) {
            for (Int x = a; x < side; x -= p)
                for (Int y = b; y < side; y -= p) {
                    keep[side*x+y] = 0;
                    ++points;
                }
        } else if (fast && p > side) {
            solve(p,a,b,side,0);
        } else {
            Int first = b;
            for (int y = 0; y < side; ++y) {
                for (Int x = first; x < side; x += p) {
                    keep[side*x+y] = 0;
                    ++points;
                }
                first += a;
                if (first >= p) first -= p;
            }
        }
    }
};

static void report(const Mask& keep) {
    Mask ids;
    for (int i = 0; i < int(keep.size()); ++i)
        if (keep[i])
            for (int j = 0; j < 32; j += 8)
                ids.push_back((i >> j)&255);
    uint8_t hash[32];
#ifdef __APPLE__
    CC_SHA256(ids.data(),CC_LONG(ids.size()),hash);
#else
    SHA256(ids.data(),ids.size(),hash);
#endif
    std::printf("survivors=%zu sha256=",ids.size()/4);
    for (auto byte : hash) std::printf("%02x",byte);
    std::puts("");
}

// Check labels independently from the line equations, evaluating the norm directly.
static void direct_checks(const Mask& keep) {
    std::vector<int> sample;
    for (int i = 0; i < side*side; i += 32749) sample.push_back(i);
    for (int i = 0; sample.size() < 64 && i < side*side; ++i)
        if (keep[i] && i%32749) sample.push_back(i);
    Mask status(sample.size(),1), prime(limit+1,1);
    double log_ratio = 0;
    for (Int p = 2; p <= limit; ++p) {
        if (!prime[p]) continue;
        for (Int j = p*p; j <= limit; j += p) prime[j] = 0;
        if (p <= 3) continue;
        log_ratio += std::log1p((p%4 == 1 ? -1.0 : 1.0)/p);
        Int r = power(2,scale,p);
        for (size_t j = 0; j < sample.size(); ++j) {
            if (!status[j]) continue;
            Int u = 3+6*(sample[j]/side), v = 1+6*(sample[j]%side);
            Int a = (1+r*u)%p;
            if ((a*a+r*v*v)%p == 0) status[j] = 0;
        }
    }
    for (size_t j = 0; j < sample.size(); ++j)
        assert(status[j] == keep[sample[j]]);
    std::printf("direct checks=%zu local ratio=%.9f\n",sample.size(),std::exp(log_ratio));
}

static double seconds() { return double(std::clock())/CLOCKS_PER_SEC; }

int main() {
    // Check all small line maps individually, including narrow hit sets.
    for (const auto& line : split_lines(30,4096)) {
        if (line.p <= side) continue;
        Sieve a,b;
        a.strike(line,false);
        b.strike(line,true);
        assert(a.points == b.points && a.keep == b.keep);
    }
    double start = seconds();
    const auto lines = split_lines(scale,limit);
    double setup = seconds()-start;
    std::printf("lines and inert grids=%zu setup_s=%.6f\n",lines.size(),setup);
    std::array<std::vector<double>,2> elapsed;
    for (int cycle = 0; cycle < 4; ++cycle) {
        Sieve ordinary, fast;
        for (int i = 0; i < 2; ++i) {
            bool recurse = (i+cycle)%2;
            Sieve& current = recurse ? fast : ordinary;
            start = seconds();
            for (const auto& l : lines) current.strike(l,recurse);
            elapsed[recurse].push_back(seconds()-start);
        }
        assert(ordinary.keep == fast.keep && ordinary.points == fast.points);
        if (!cycle) {
            std::printf("point visits=%llu recursion frames=%llu\n",fast.points,fast.frames);
            report(fast.keep);
            direct_checks(fast.keep);
        }
    }
    for (auto& t : elapsed) std::sort(t.begin(),t.end());
    double slow = (elapsed[0][1]+elapsed[0][2])/2;
    double fast = (elapsed[1][1]+elapsed[1][2])/2;
    std::printf("row_s=%.6f recursion_s=%.6f ratio=%.4f with_setup=%.4f\n",
                slow,fast,slow/fast,(setup+slow)/(setup+fast));
}
