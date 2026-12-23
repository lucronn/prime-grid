// Scan the possible differences between any two integer labels, including even partners.
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <ctime>
#include <vector>
#include "grid_record_horizon.cpp"

namespace {
using U = uint64_t;
using I = int64_t;
using Wide = __uint128_t;
constexpr int R = 166096393;
constexpr unsigned lanes = 8;
constexpr unsigned block = 1u << 22;
using Pack = std::array<U, lanes>;

// The negative inverse power ladder follows proth_eta_band34.cpp, with the
// smaller exponent R and 57-bit moduli. Montgomery scale is 2^64.
Pack centers(const Pack& primes) {
    constexpr unsigned steps = 21;
    constexpr unsigned adjust = (80u << steps) - 64 - R;
    static_assert(adjust < (1u << steps));
    Pack inverse, result;
    std::array<I, lanes> value;
    for (unsigned i = 0; i < lanes; ++i) {
        U p = primes[i];
        U x = (3*p) ^ 2;
        for (int k = 0; k < 4; ++k) x *= 2-p*x;
        assert(p*x == 1);
        inverse[i] = x;
        value[i] = (Wide(p)*(x & 65535)) >> 16;
    }
    for (int bit = steps-1; bit >= 0; --bit) {
        I scale = 1 + ((adjust >> bit) & 1);
        for (unsigned i = 0; i < lanes; ++i) {
            Wide square = __int128_t(value[i])*value[i];
            U correction = U(square)*inverse[i];
            I top = (Wide(correction)*primes[i]) >> 64;
            value[i] = scale*(top - I(square >> 64));
        }
    }
    for (unsigned i = 0; i < lanes; ++i) {
        I p = primes[i], x = value[i];
        if (x < 0) x += p;
        if (x >= p) x -= p;
        assert(x >= 0 && x < p);
        result[i] = x;
    }
    return result;
}

struct Root {
    unsigned p;
    unsigned next[2];
};

struct Record {
    I label;
    I prime;
    I gap;
};

// Reduce both signs into (radius-p,radius]. A sum can need two subtractions
// when an odd gap lies near p/2 and the center is near p.
static I centered(I j, I p, I radius) {
    if (j < 0) j += p;
    if (j >= p) j -= p;
    if (j > radius) j -= p;
    return j;
}

struct Collector {
    unsigned radius, length;
    const uint8_t *flags;
    Record *records;
    size_t capacity;
    size_t count = 0, tested = 0;
    unsigned used = 0;
    Pack primes{}, gaps{};

    void flush() {
        for (unsigned i = used; i < lanes; ++i) primes[i] = 3;
        Pack mid = centers(primes);
        for (unsigned i = 0; i < used; ++i) {
            I p = primes[i], gap = gaps[i];
            I shift = (gap + ((gap & 1) ? p : 0))/2;
            for (I raw : {I(mid[i])-shift, I(mid[i])+shift}) {
                I j = centered(raw, p, radius);
                if (j < -I(radius)) continue;
                constexpr int row[] = {-1,-1,0,-1,1,-1,-1,-1,2,-1,3,-1};
                unsigned offset = unsigned(j + radius);
                int index = row[offset % 12];
                if (index < 0 || flags[index*length + offset/12] == 2) continue;
                if (count < capacity) records[count] = {j,p,gap};
                ++count;
            }
        }
        used = 0;
    }

    void add(unsigned gap, U p) {
        if (2*U(gap) > p) return; // The smaller root p-gap was already visited.
        primes[used] = p;
        gaps[used] = gap;
        ++tested;
        if (++used == lanes) flush();
    }
};
} // namespace

extern "C" int64_t cross_screen(unsigned bits, unsigned cutoff_bits, unsigned radius,
                                 const uint8_t *flags, Record *records, size_t capacity) {
    // The same code runs on shorter signed strips with fixed R for the controls.
    assert(bits >= 9 && bits <= 57 && (bits & 1));
    assert(2*cutoff_bits > bits && cutoff_bits < bits);
    U top = U(1) << bits;
    U cutoff = U(1) << cutoff_bits;
    unsigned end = 2*radius;
    assert(radius % 12 == 11 && U(end)*end < top && end < cutoff);
    for (I x = -101; x < 202; ++x) {
        I j = centered(x, 101, 35);
        assert((j >= -35) == ((x+136)%101 <= 70));
        if (j >= -35) assert(j == (x+136)%101-35);
    }
    const auto start = std::clock();
    std::vector<Root> roots;
    roots.reserve(1u << std::max(1, int(bits-cutoff_bits)-5));
    int result = visit_primes(2, top/cutoff, [&](U p) {
        if (p % 8 == 1 || p % 8 == 7) {
            unsigned u = (sqrt_two(p) << ((bits-1)/2)) % p;
            assert(U(u)*u % p == top % p && u);
            roots.push_back({unsigned(p), {u, unsigned(p)-u}});
        }
        return 0;
    });
    assert(result == 0);
    Collector hits{radius, end/12+1, flags, records, capacity};
    std::vector<U> rest(std::min(block, end));
    for (unsigned lo = 1; lo <= end; lo += block) {
        unsigned hi = std::min(lo+block, end+1);
        for (unsigned v = lo; v < hi; ++v) {
            U n = top-U(v)*v;
            rest[v-lo] = n >> __builtin_ctzll(n);
        }
        for (auto &entry : roots) {
            U p = entry.p;
            for (unsigned &v : entry.next) {
                for (; v < hi; v += p) {
                    U &n = rest[v-lo];
                    assert(n % p == 0);
                    do n /= p; while (n % p == 0);
                }
            }
        }
        for (unsigned v = lo; v < hi; ++v) {
            U q = rest[v-lo];
            if (q > cutoff) hits.add(v, q);
        }
        if (bits == 57 && (lo/block % 16 == 15 || hi == end+1)) {
            std::printf("Differences %u/%u, center calculations %zu, records %zu, CPU %.2fs\n",
                        hi-1, end, hits.tested, hits.count,
                        double(std::clock()-start)/CLOCKS_PER_SEC);
            std::fflush(stdout);
        }
    }
    hits.flush();
    return hits.count <= capacity ? int64_t(hits.count) : -1;
}
