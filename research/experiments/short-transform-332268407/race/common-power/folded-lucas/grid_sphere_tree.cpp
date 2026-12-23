// Dense and sparse scans of 2^e - z^2 on the small control grids.
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <numeric>
#include <vector>

namespace {
struct Point {
    int u;
    int y;
    int z;
};

template <typename Visit>
void walk(Point p, int remaining, const Visit& visit) {
    if (remaining == 0) {
        visit(p);
        return;
    }
    int x = 2*p.u;
    int triple = 3*p.y;
    walk({p.z, -p.y-x, triple-x}, remaining-1, visit);
    walk({p.z, -p.y+x, triple+x}, remaining-1, visit);
}

struct Entry {
    int u = 0;
    int y = 0;
    int count = 0;
};

// On these grids n < 2^32, so products of residues fit in uint64_t.
uint64_t power(uint64_t base, uint32_t exponent, uint32_t n) {
    uint64_t result = 1;
    while (exponent) {
        if (exponent & 1) result = result*base % n;
        exponent >>= 1;
        if (exponent) base = base*base % n;
    }
    return result;
}

bool prime(uint32_t n) {
    // Inputs are 7 modulo 24. Possible odd prime divisors are +/-1 mod 8.
    for (unsigned p : {7u, 17u, 23u, 31u, 41u, 47u, 71u, 73u, 79u, 89u, 97u}) {
        if (n % p == 0) return n == p;
    }
    for (unsigned base : {2u, 7u, 61u}) {
        if (n == base) return true;
        uint64_t r = power(base, (n-1)/2, n);
        if (r != 1 && r != n-1) return false;
    }
    return true;
}

uint64_t twice(uint64_t a, uint32_t n) {
    return (a*a+n-2) % n;
}

uint64_t odd_trace(uint64_t x, unsigned k, uint32_t n) {
    if (k == 1) return x;
    uint64_t a = x;
    uint64_t b = twice(x, n);
    for (int i = 30-__builtin_clz(k); i > 0; --i) {
        uint64_t middle = (a*b+n-x) % n;
        if (k >> i & 1) {
            a = middle;
            b = twice(b, n);
        } else {
            b = middle;
            a = twice(a, n);
        }
    }
    return (a*b+n-x) % n;
}

bool lucas(int r, int b, int j, uint32_t n) {
    uint64_t x = 4;
    for (int i = 0; i < r; ++i) x = twice(x, n);
    uint64_t y = x;
    for (int i = r; i < 2*r-1; ++i) y = twice(y, n);
    unsigned top = (2u << (2*b))-j*j;
    return (odd_trace(y, top, n)+odd_trace(x, std::abs(j), n)) % n == 0;
}
}  // namespace

// result[z/2] for every positive odd z <= floor(sqrt(2^e)).
extern "C" void dense(int e, int limit, int mode, uint8_t* result) {
    int size = (limit+1)/2;
    if (mode == 0) {
        std::fill(result, result+size, 0);
        walk({1,1,1}, (e-3)/2, [result](Point p) {
            result[std::abs(p.z)/2] ^= 1;
        });
    } else if (mode == 1) {
        std::vector<Entry> entries(size);
        walk({1,1,1}, (e-3)/2, [&](Point p) {
            Entry& item = entries[std::abs(p.z)/2];
            item = {p.u, p.y, item.count+1};
        });
        for (int i = 0; i < size; ++i) {
            const Entry& item = entries[i];
            result[i] = item.count == 1 && std::gcd(item.u, item.y) == 1;
        }
    } else {
        for (int z = 1; z <= limit; z += 2) {
            uint32_t n = (1u << e)-unsigned(z)*z;
            result[z/2] = z % 3 != 0 && prime(n);
        }
    }
}

// The actual sparse family. A zero output at an ineligible j means skipped.
extern "C" void sparse(int r, int b, int bound, int mode, uint8_t* result) {
    int e = 2*r+2*b+1;
    std::fill(result, result+2*bound+1, 0);
    if (mode == 0) {
        std::vector<Entry> entries(2*bound+1);
        int stride = 1 << r;
        walk({1,1,1}, (e-3)/2, [&](Point p) {
            if ((p.z-1) % stride) return;
            int j = (p.z-1)/stride;
            if (j % 2 == 0) return;
            Entry& item = entries[j+bound];
            item = {p.u, p.y, item.count+1};
        });
        for (int j = -bound; j <= bound; ++j) {
            const Entry& item = entries[j+bound];
            result[j+bound] = item.count == 1 && std::gcd(item.u, item.y) == 1;
        }
    } else {
        for (int j = -bound; j <= bound; ++j) {
            int z = 1 + (1 << r)*j;
            if (j % 2 == 0 || z % 3 == 0) continue;
            uint32_t n = (1u << e)-unsigned(z)*unsigned(z);
            result[j+bound] = lucas(r, b, j, n);
        }
    }
}

// Forward transfer on (U,Y), independent of the inverse permutation on (U,Z).
// The input size is a power of two through 2048 in the replay.
extern "C" void forward(int depth, unsigned size, uint8_t* parity) {
    const unsigned half = size/2;
    std::vector<unsigned> square(size), inverse(size);
    for (unsigned i = 0; i < size; ++i) {
        square[i] = (i+2*i*i) % size;
        inverse[square[i]] = i;
    }
    std::vector<uint8_t> state(half*size), next(half*size);
    state[0] = 1;
    unsigned phase = 1;
    for (int m = 0; m <= depth; ++m) {
        std::fill(next.begin(), next.end(), 0);
        for (unsigned u = 0; u < half; ++u) {
            unsigned fixed = phase-1-4*square[u];
            for (unsigned y = 0; y < size; ++y) {
                if (!state[u*size+y]) continue;
                unsigned z = inverse[(fixed-3*square[y]) % size];
                if (m == depth) {
                    parity[z] ^= 1;
                    continue;
                }
                unsigned row = (z % half)*size;
                next[row+(2*u-y) % size] ^= 1;
                next[row+(-2*u-y-1) % size] ^= 1;
            }
        }
        state.swap(next);
        phase = (phase*4) % size;
    }
}
