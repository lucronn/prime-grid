// Exact divisibility on the balanced grid from low-degree power characters.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <cstdio>
#include <ctime>
#include <fstream>
#include <string>
#include <vector>

#ifdef NDEBUG
#error Run this sieve with assertions enabled.
#endif

using I = std::int64_t;
using U = std::uint64_t;
using Mask = std::vector<unsigned char>;
constexpr int height = 83048203, last = 52397582;
constexpr int stride = 15601, row_width = (last-1)/stride+1;
constexpr U lower = 5395326771760153551ULL;
constexpr int max_prime = 32000000;
constexpr int table_size = 32768;

struct Point {
    I x, y;
    Point operator+(Point b) const { return {x+b.x, y+b.y}; }
    Point operator-(Point b) const { return {x-b.x, y-b.y}; }
    Point operator*(I c) const { return {x*c, y*c}; }
    I cross(Point b) const { return x*b.y-y*b.x; }
    I dot(Point b) const { return 12*x*b.x+y*b.y; }
};

// ξ=1330k−389r, η=15601k−4563r, with k=floor(βr).
constexpr Point corners[] = {{-1329,-16288}, {-1329,-1}, {3299,-16288}, {3299,-1}};

struct Range {
    I first, last;
    I size() const { return last-first+1; }
};

I floor_div(I n, I q) {
    return n/q - (n%q < 0);
}

Range project(Point origin, Point vector, I determinant) {
    I low = (corners[0]-origin).cross(vector), high = low;
    for (Point corner : corners) {
        I z = (corner-origin).cross(vector);
        low = std::min(low,z);
        high = std::max(high,z);
    }
    return {-floor_div(-low, determinant), floor_div(high, determinant)};
}

U power(U base, I exponent, U p) {
    const I period = I(p)-1;
    exponent %= period;
    if (exponent < 0) exponent += period;
    U result = 1;
    for (; exponent; exponent >>= 1) {
        if (exponent & 1) result = result*base%p;
        base = base*base%p;
    }
    return result;
}

struct Plane {
    Point origin{0,0}, u{1,0}, v{0,1};
    U a, b, target;
    I order;
    explicit Plane(U p) {
        // a^ξ b^η = target is the original trial condition.
        U rstep = 81*power(16,-1,p)%p;
        U kstep = power(256,-1,p);
        a = power(rstep,15601,p)*power(kstep,4563,p)%p;
        b = power(rstep,-1330,p)*power(kstep,-389,p)%p;
        target = (p-power(36,-1,p))*power(2,-4*height,p)%p;
        order = (p-1)/4;
    }

    // The parameterization is origin + x u + y v, with a^x b^y = target.
    bool restrict_prime(int q, U p) {
        assert(order%q == 0);
        order /= q;
        U left = power(a,order,p), right = power(b,order,p);
        U need = power(target,order,p);
        if (left == 1 && right == 1) return need == 1;
        if (left == 1) {
            std::swap(left,right);
            std::swap(a,b);
            std::swap(u,v);
        }
        // Enumerate the q residues for the intercept and step of the admissible line.
        int shift = -1, step = -1;
        U t = 1;
        for (int i = 0; i < q && (shift < 0 || step < 0); ++i) {
            if (t == need) shift = i;
            if (t*right%p == 1) step = i;
            t = t*left%p;
        }
        assert(shift >= 0 && step >= 0);
        origin = origin + u*shift;
        v = v + u*step;
        u = u*q;
        target = target*power(a,-shift,p)%p;
        b = b*power(a,step,p)%p;
        a = power(a,q,p);
        return true;
    }

    void reduce(U p) {
        // Shorten a basis of the surviving integer lattice in the rectangle's aspect ratio.
        while (true) {
            if (u.dot(u) > v.dot(v)) {
                std::swap(u,v);
                std::swap(a,b);
            }
            I d = u.dot(u), t = u.dot(v);
            if (2*std::abs(t) <= d) break;
            I multiple = floor_div(t+d/2,d);
            v = v - u*multiple;
            b = b*power(a,-multiple,p)%p;
        }
        if (u.cross(v) < 0) {
            v = v*(-1);
            b = power(b,-1,p);
        }
    }
};

struct Totals {
    I primes = 0, visits = 0, pairs = 0, incidences = 0, fresh = 0;
    int peak = 0, peak_prime = 0;
    std::ofstream *certificates = nullptr;
};

void record(Point pt, U p, Mask &mask, Totals &totals, int &new_hits) {
    I r = 15601*pt.x - 1330*pt.y;
    I k = 4563*pt.x - 389*pt.y;
    if (r < 1 || r > last) return;
    __uint128_t product = __uint128_t(r)*lower;
    assert((product >> 64) == ((product+r) >> 64));
    if (k != I(product >> 64)) return;
    ++totals.incidences;
    auto &entry = mask[((r-1)%stride)*row_width+(r-1)/stride];
    if (!entry) {
        I v = height-r-2*k;
        // Validate every new exclusion against the unreduced formula.
        assert(36*power(3,4*r,p)%p*power(2,4*v,p)%p == p-1);
        if (totals.certificates) {
            const std::uint32_t pair[] = {std::uint32_t(r),std::uint32_t(p)};
            totals.certificates->write(reinterpret_cast<const char *>(pair),sizeof pair);
        }
        ++new_hits;
        ++totals.fresh;
    }
    entry |= 2;
}

struct Bucket {
    int stamp = 0, head = -1;
};

struct Term {
    U value;
    int previous;
};

int bucket(U value) {
    return (value*11400714819323198485ULL) >> (64-15);
}

void trial(int prime, Mask &mask, Totals &totals, const std::vector<int> &characters) {
    U p = prime;
    ++totals.primes;
    Plane grid(p);
    for (int q : characters) {
        while (grid.order%q == 0) {
            if (!grid.restrict_prime(q,p)) return;
        }
    }
    grid.reduce(p);
    I det = grid.u.cross(grid.v);
    Range xs = project(grid.origin,grid.v,det);
    Range ys = project(grid.origin,grid.u*(-1),det);
    if (xs.size() <= 0 || ys.size() <= 0) return;
    if (xs.size() > ys.size()) {
        std::swap(grid.a,grid.b);
        std::swap(grid.u,grid.v);
        std::swap(xs,ys);
    }
    static std::array<Bucket,table_size> heads;
    static std::vector<Term> terms;
    terms.resize(xs.size());
    totals.visits += xs.size()+ys.size();
    U value = power(grid.a,xs.first,p);
    for (int i = 0; i < xs.size(); ++i) {
        Bucket &slot = heads[bucket(value)];
        terms[i] = {value, slot.stamp == prime ? slot.head : -1};
        slot = {prime,i};
        value = value*grid.a%p;
    }
    int new_hits = 0;
    U wanted = grid.target*power(grid.b,-ys.last,p)%p;
    for (I j = ys.last; j >= ys.first; --j) {
        const Bucket &slot = heads[bucket(wanted)];
        if (slot.stamp == prime) {
            for (int i = slot.head; i >= 0; i = terms[i].previous) {
                if (terms[i].value == wanted) {
                    ++totals.pairs;
                    Point pt = grid.origin + grid.u*(xs.first+i) + grid.v*j;
                    record(pt,p,mask,totals,new_hits);
                }
            }
        }
        wanted = wanted*grid.b%p;
    }
    if (new_hits > totals.peak) {
        totals.peak = new_hits;
        totals.peak_prime = prime;
    }
}

int main(int argc, char **argv) {
    assert(argc == 5 || argc == 6);
    Mask mask(stride*row_width);
    std::ifstream initial(argv[1],std::ios::binary);
    initial.read(reinterpret_cast<char *>(mask.data()),mask.size());
    assert(initial && initial.peek() == EOF);
    std::ifstream pixels(argv[2],std::ios::binary);
    int limit = std::stoi(argv[4]);
    std::vector<int> characters;
    for (int q = 2; q <= 193; ++q) {
        bool is_prime = true;
        for (int j = 2; j*j <= q; ++j) if (!(q%j)) is_prime = false;
        if (is_prime) characters.push_back(q);
    }
    std::uint32_t p;
    // A fifth argument selects a single interval (lower,limit] and a witness
    // stream. Each record gives the first new divisor at one open position.
    if (argc == 6) {
        int previous = std::stoi(argv[5]);
        assert(previous >= 1000000 && previous < limit && limit <= 70000000);
        std::ofstream out(argv[3],std::ios::binary);
        Totals totals;
        totals.certificates = &out;
        auto start = std::clock();
        while (pixels.read(reinterpret_cast<char *>(&p),sizeof p)) {
            assert(int(p) > previous && int(p) <= limit && p%12 == 1);
            previous = int(p);
            trial(previous,mask,totals,characters);
        }
        out.close();
        assert(out && pixels.eof() && !pixels.gcount());
        std::printf("Trial primes %lld incidences %lld fresh %lld peak %d at %d CPU %.4f\n",
                    totals.primes,totals.incidences,totals.fresh,totals.peak,
                    totals.peak_prime,double(std::clock()-start)/CLOCKS_PER_SEC);
        return 0;
    }
    assert(limit == 2000000 || limit == 4000000 || limit == 8000000 ||
           limit == 16000000 || limit == max_prime);
    bool more = bool(pixels.read(reinterpret_cast<char *>(&p),sizeof p));
    I remaining = 8930928;
    int previous = 1000000;
    for (int bound = 2000000; bound <= limit; bound *= 2) {
        Totals totals;
        auto start = std::clock();
        while (more && int(p) <= bound) {
            assert(int(p) > previous && p%12 == 1);
            previous = int(p);
            trial(previous,mask,totals,characters);
            more = bool(pixels.read(reinterpret_cast<char *>(&p),sizeof p));
        }
        remaining -= totals.fresh;
        auto stop = std::clock();
        std::printf("To %d primes %lld visits %lld pairs %lld incidences %lld new %lld open %lld "
                    "peak %d at %d seconds %.4f\n",bound,totals.primes,totals.visits,totals.pairs,
                    totals.incidences,totals.fresh,remaining,totals.peak,totals.peak_prime,
                    double(stop-start)/CLOCKS_PER_SEC);
        std::fflush(stdout);
        if (bound == 2000000 || bound == limit) {
            std::ofstream out(std::string(argv[3])+std::to_string(bound),std::ios::binary);
            out.write(reinterpret_cast<char *>(mask.data()),mask.size());
            out.close();
            assert(out);
        }
    }
    assert(!more && pixels.eof());
}
