// Transfer archived residue classes to a two-coordinate grid using narrow strips.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <fstream>
#include <utility>
#include <vector>
#include "grid_record_normtree.h"

#ifdef NDEBUG
#error Compile with checks enabled.
#endif

using Int = int64_t;
using Record = std::pair<Int,Int>;  // prime, challenge residue
using Records = std::vector<Record>;
constexpr Int side = 1024, last = side-1, origin = 402653185;
constexpr Int width = (1+6*last)*last;

static Int mod(Int value, Int q) {
    Int r = value % q;
    return r < 0 ? r+q : r;
}

static Int half(Int value, Int q) {
    return (value+(value%2)*q)/2;
}

static Int offset_from_h(Int h, Int q) {
    Int value = half(mod(h-origin,q),q);
    while (value % 3) value += q;
    return value/3;
}

// Read a supplied root h of 1+2^332192810 h mod q and return (h-origin)/6.
static Int challenge(int archive, Int i, Int q) {
    assert(q > (1<<27) && q < (1LL<<34) && q%2 && q%3);
    Int h;
    if (archive == 0 || (archive == 1 && i >= (1LL<<31))) {
        i %= 1LL<<31;
        assert(i < (1<<27) && q < (1<<30));
        constexpr Int scale = 59604644775390625LL;  // 5^24
        h = (scale % q)*(1+6*i) % q;
        for (int j = 0; j < 58; ++j) h = half(h,q);
    } else if (archive == 1) {
        assert(i < (1<<27));
        h = mod(-((1LL<<30)+1+6*i), q);
        h = half(half(h,q),q);
    } else {
        assert(i < (1<<26));
        h = 2+3*i;
        for (int j = 0; j < 3; ++j) h = half(h,q);
    }
    return offset_from_h(h,q);
}

static Records read(int archive, const char* path) {
    std::ifstream input(path,std::ios::binary);
    assert(input);
    Records data;
    uint64_t z;
    while (input.read(reinterpret_cast<char*>(&z),8)) {
        int shift = archive == 4 ? 26 : 32;
        Int i = z % (1LL<<shift);
        Int q = z >> shift;
        data.emplace_back(q,challenge(archive,i,q));
    }
    assert(input.eof() && !input.gcount());
    return data;
}

// d=(1+6x)y. Choose c>0, r=c*origin mod q to make c*d+r*x narrow.
// 'prior' is the previous signed cofactor in the Euclidean algorithm.
struct Direction {
    Int c, r, prior, low, high;
};

static Direction narrow(Int q) {
    Int r0 = q, r = origin%q, c0 = 0, c = 1;
    Direction best = {0,0,0,0,INT64_MAX};
    while (std::abs(c) < side) {
        Int a = std::abs(c), b = c > 0 ? r : -r;
        assert(b*c0-a*r0 == -q);
        Int low = std::min<Int>(0,b*last);
        Int high = std::max(a*last, b*last+a*width);
        if (high-low < best.high-best.low)
            best = {a,b,c0,low,high};
        assert(r > 0);
        Int step = r0/r;
        Int next = c0-step*c;
        r0 -= step*r;
        std::swap(r0,r);
        c0 = c;
        c = next;
    }
    return best;
}

static void project(Int q, Int offset, const Direction& dir, Records& hits) {
    auto [c,r,prior,low,high] = dir;
    Int base = c*offset;
    Int first = low+mod(base-low,q);
    if (first > high) return;
    Int x0 = mod(prior*((base-first)/q),c);
    for (Int t = first; t <= high; t += q) {
        for (Int x = x0; x < side; x += c) {
            Int num = t-r*x, den = c*(1+6*x);
            if (num >= 0 && num <= last*den && num%den == 0)
                hits.emplace_back(q,side*x+num/den);
        }
        x0 -= prior;
        if (x0 < 0) x0 += c;
        if (x0 >= c) x0 -= c;
    }
}

// Independent control for the projection, advancing the original residue by one row.
static Records ordinary(const Records& roots) {
    Records hits;
    for (auto [q,d] : roots) {
        Int step = origin % q;
        for (Int x = 0; x < side; ++x) {
            Int u = 1+6*x;
            if (d <= u*last && d%u == 0)
                hits.emplace_back(q,side*x+d/u);
            d -= step;
            if (d < 0) d += q;
        }
    }
    return hits;
}

static double seconds() { return double(std::clock())/CLOCKS_PER_SEC; }

static Int direct_offset(Int q) {
    Int x = 1, z = (q+1)/2;
    for (int k = 332192810; k; k >>= 1) {
        if (k&1) x = __uint128_t(x)*z%q;
        z = __uint128_t(z)*z%q;
    }
    return offset_from_h(-x,q);
}

// The norm archive supplies (j,q) with (j+2^-166096393)^2 = 2^55 mod q.
static Int norm_offset(Int root, Int q) {
    Int h = -(root*root%q);
    h = mod(h,q);
    for (int bit = 0; bit < 24; ++bit) h = half(h,q);
    return offset_from_h(h,q);
}

static void norm_scan(const char* path, std::ofstream& out) {
    struct Pixel { int32_t j; uint32_t q; };
    static_assert(sizeof(Pixel) == 8);
    double start = seconds();
    std::ifstream input(path,std::ios::binary);
    std::vector<Pixel> data;
    std::vector<uint8_t> pixels(limit/32+1);
    Pixel row;
    while (input.read(reinterpret_cast<char*>(&row),sizeof(row))) {
        assert(row.q > low && row.q <= limit);
        pixels[row.q>>5] |= 1 << ((row.q>>2)&7);
        data.push_back(row);
    }
    assert(input.eof() && !input.gcount());
    Records paired, possible;
    size_t i = 0, double_roots = 0, single_roots = 0;
    auto visit = [&](Int q, Int w, Int left) {
        assert(w*w == left*q+2 && i < data.size() && data[i].q == q);
        Int j = data[i++].j;
        Int other = j;
        while (i < data.size() && data[i].q == q) {
            Int next = data[i++].j;
            if ((next-j)%q) other = next;
        }
        auto dir = narrow(q);
        if (j != other) {
            ++double_roots;
            Int root = half(mod(-j-other,q),q);
            project(q,norm_offset(root,q),dir,paired);
        } else {
            ++single_roots;
            Int shift = (w<<27)%q;
            project(q,norm_offset(mod(shift-j,q),q),dir,possible);
            project(q,norm_offset(mod(-shift-j,q),q),dir,possible);
        }
    };
    tree(pixels.data(),visit,2,1,2);
    assert(i == data.size());
    size_t proposed = possible.size();
    possible.erase(std::remove_if(possible.begin(),possible.end(),[](auto item) {
        auto [q,id] = item;
        Int x = id/side, y = id%side;
        return (origin*x+(1+6*x)*y)%q != direct_offset(q);
    }),possible.end());
    std::sort(possible.begin(),possible.end());
    possible.erase(std::unique(possible.begin(),possible.end()),possible.end());
    double middle = seconds();
    Records roots;
    for (auto p : data)
        if (roots.empty() || roots.back().first != p.q)
            roots.emplace_back(p.q,direct_offset(p.q));
    auto direct = ordinary(roots);
    double finish = seconds();
    Records all = paired;
    all.insert(all.end(),possible.begin(),possible.end());
    std::sort(all.begin(),all.end());
    std::sort(direct.begin(),direct.end());
    assert(all == direct);
    std::printf("Norm pairs %zu hits %zu singles %zu check %zu hits %zu\n",
                double_roots,paired.size(),single_roots,proposed,possible.size());
    std::printf("Norm CPU s tree/strips %.4f ordinary %.4f\n",middle-start,finish-middle);
    for (auto [q,id] : paired) out << 1 << ' ' << q << ' ' << id << '\n';
    for (auto [q,id] : possible) out << 2 << ' ' << q << ' ' << id << '\n';
}

int main(int argc, char** argv) {
    assert(argc == 8);
    const uint16_t marker = 1;
    assert(*reinterpret_cast<const uint8_t*>(&marker) == 1);
    Records roots;
    double start = seconds();
    for (int i = 0; i < 5; ++i) {
        auto items = read(i,argv[i+1]);
        roots.insert(roots.end(),items.begin(),items.end());
    }
    size_t total = roots.size();
    std::sort(roots.begin(),roots.end());
    roots.erase(std::unique(roots.begin(),roots.end()),roots.end());
    for (size_t i = 1; i < roots.size(); ++i) assert(roots[i-1].first < roots[i].first);
    double prepared = seconds();
    Records hits;
    for (auto [q,offset] : roots) project(q,offset,narrow(q),hits);
    double middle = seconds();
    for (auto [q,offset] : roots) assert(offset == direct_offset(q));
    double checked = seconds();
    auto control = ordinary(roots);
    double finish = seconds();
    std::sort(hits.begin(),hits.end());
    assert(hits == control);
    std::printf("Archive rows %zu unique roots %zu grid hits %zu\n",total,roots.size(),hits.size());
    std::printf("CPU s setup %.4f strips %.4f audit %.4f ordinary %.4f\n",
                prepared-start,middle-prepared,checked-middle,finish-checked);
    std::ofstream out(argv[7]);
    for (auto [q,id] : hits) out << 0 << ' ' << q << ' ' << id << '\n';
    roots.clear();
    roots.shrink_to_fit();
    norm_scan(argv[6],out);
    out.close();
    assert(out);
}
