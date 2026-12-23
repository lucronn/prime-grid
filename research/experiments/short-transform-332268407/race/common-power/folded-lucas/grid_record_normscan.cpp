// Route eligible Prime Grid pixels to the two residue classes of a large strip.
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <initializer_list>
#include "grid_record_normtree.h"
#ifdef BENCHMARK_ROOTS
#include "grid_record_normbenchmark.h"
#endif

using U = uint64_t;
using Wide = __uint128_t;
constexpr int radius = 189812531;
constexpr int count = 31635422;
constexpr int r = 166096393;
constexpr int b = 27;

template<class Product>
static U power_r(U base, U modulus) {
    U value = 1;
    for (int exponent = r; exponent; exponent >>= 1) {
        if (exponent & 1) value = Product(value) * base % modulus;
        base = Product(base) * base % modulus;
    }
    return value;
}

struct Record {
    int32_t j;
    uint32_t p;
};

static bool square_or_higher(int j, U p) {
    // Check the exact sparse expansion A * (A * (2^55 - j^2) - 2j) - 1.
    U m = p*p;
    U a = power_r<Wide>(2, m);
    U leading = (U(2) << (2*b)) - int64_t(j)*j;
    U middle = (Wide(a)*leading + m - 2LL*j) % m;
    U remainder = Wide(a)*middle % m;
    assert(remainder % p == 1);
    return remainder == 1;
}

extern "C" int norm_scan(uint8_t *pixels, uint8_t *flags, Record *out,
                         int capacity, Record *squares, int square_capacity, int use_direct) {
    static_assert(sizeof(Record) == 8);
    static_assert(radius % 12 == 11 && 2 * radius / 12 + 1 == count);
    // Each class occupies a contiguous block in the old mask.
    constexpr int row[] = {-1, -1, 0, -1, 1, -1, -1, -1, 2, -1, 3, -1};
    int records = 0, exceptional = 0, primes = 0, matches = 0;
    bool overflow = false;
    auto strike = [&](int p, U root, int left) {
        if (left) assert(root*root == U(left)*p + 2);
        else assert(root*root % p == 2);
        pixels[p >> 5] ^= 1 << ((p >> 2) & 7);
        ++primes;
        int shift = (root << b) % p;
        int center = p - power_r<U>((p+1)/2, p);
        for (int sign : {-1, 1}) {
            int first = (center + sign*shift + p + radius) % p;
            for (int offset = first; offset <= 2*radius; offset += p) {
                int block = row[offset % 12];
                if (block == -1) continue;
                ++matches;
                uint8_t &status = flags[block*count + offset/12];
                if (status == 2) continue;
                int j = offset - radius;
                if (square_or_higher(j, p)) {
                    if (exceptional == square_capacity) {
                        overflow = true;
                        return;
                    }
                    squares[exceptional++] = {j, uint32_t(p)};
                    continue;
                }
                if (records == capacity) {
                    overflow = true;
                    return;
                }
                out[records++] = {j, uint32_t(p)};
                status = 2;
            }
        }
    };
    if (use_direct) {
#ifdef BENCHMARK_ROOTS
        direct(pixels, strike);
#else
        return -2;
#endif
    } else {
        tree(pixels, strike, 2, 1, 2);
    }
    std::printf("Norm pixels %d, matches %d, new first-power witnesses %d, square hits %d\n",
                primes, matches, records, exceptional);
    std::fflush(stdout);
    return overflow ? -1 : records;
}
