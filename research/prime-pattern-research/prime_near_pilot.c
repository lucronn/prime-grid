// Two reductions of the same 2048-bit start for the L^2 - 2 search.
#include <inttypes.h>
#include <stdio.h>
#include <time.h>

#include "prime_two_roots.h"

enum { D = 166094357, WORDS = 32, SAMPLE = 2048, PASSES = 5 };
static u64 origin[WORDS], multiplier[WORDS], primes[SAMPLE];

struct pair {
    u64 first, second;
};

static struct pair results[2][SAMPLE];

static void initialize(void) {
    u64 x = 20261219;
    for (int j = 0; j < WORDS; ++j) {
        x = x*UINT64_C(6364136223846793005)+1;
        origin[j] = x;
    }
    origin[0] >>= 8;
    u64 carry = 3;
    for (int j = WORDS-1; j >= 0; --j) {
        wide value = 6*(wide)origin[j]+carry;
        multiplier[j] = (u64)value;
        carry = value >> 64;
    }
    assert(!carry && multiplier[0] < (UINT64_C(1) << 61));
    multiplier[0] += UINT64_C(7) << 61;
}

static u64 reduce_start(struct modulus m, int radix) {
    u64 value = 0;
    if (!radix) {
        for (int i = 0; i < WORDS; ++i)
            value = (((wide)value << 64)+multiplier[i]) % m.p;
        return value;
    }
    u64 radix_squared = (wide)m.one*m.one % m.p;
    for (int i = 0; i < WORDS; ++i) {
        value = add_mod(m, mul(m, value, radix_squared), multiplier[i] % m.p);
    }
    return value;
}

static struct pair indices(u64 p, int radix) {
    u64 inverse = 1;
    for (int i = 0; i < 6; ++i) inverse *= 2-p*inverse;
    struct modulus m = {p, -inverse, ((wide)1 << 64) % p};
    u64 root = sqrt_two(m);
    u64 half = half_mod(m, m.one);
    u64 shift = mul(m, power(m, half, D-1), 1);
    u64 magnitude = mul(m, root, shift);
    u64 base = add_mod(m, reduce_start(m, radix), shift);
    u64 inv6 = ((wide)(6-p%6)*p+1)/6;
    u64 first = magnitude >= base ? magnitude-base : p-(base-magnitude);
    u64 negative = p-magnitude;
    u64 second = negative >= base ? negative-base : p-(base-negative);
    return (struct pair){
        (wide)first*inv6 % p,
        (wide)second*inv6 % p
    };
}

static u64 two_power(unsigned exponent, u64 p) {
    u64 result = 1;
    for (unsigned bit = 1u << 27; bit; bit >>= 1) {
        result = (wide)result*result % p;
        if (bit & exponent) result = (wide)result*2 % p;
    }
    return result;
}

static unsigned verify(int first, int end) {
    unsigned changed = 0;
    for (int j = first; j < end; ++j) {
        u64 p = primes[j], start = 0;
        struct pair r = results[0][j];
        assert(r.first == results[1][j].first && r.second == results[1][j].second);
        assert(r.first != r.second && r.first < p && r.second < p);
        for (int i = 0; i < WORDS; ++i)
            for (int shift = 56; shift >= 0; shift -= 8)
                start = ((wide)start*256+((origin[i] >> shift) & 255)) % p;
        u64 scale = two_power(D-1, p);
        wide base = 7*(wide)two_power(2045, p)+3+6*(wide)start;
        for (int i = 0; i < 2; ++i) {
            u64 b = (base+6*(wide)(i ? r.second : r.first)) % p;
            u64 wrong = (wide)b*scale % p;
            u64 length = (wrong+1) % p;
            assert((wide)length*length % p == 2);
            changed += (wide)wrong*wrong % p != 2;
        }
    }
    return changed;
}

int main(void) {
    initialize();
    unsigned bits;
    while (scanf("%u", &bits) == 1) {
        assert(bits >= 25 && bits <= 64);
        for (int j = 0; j < SAMPLE; ++j) {
            int read = scanf("%" SCNu64, &primes[j]);
            assert(read == 1 && (j ? primes[j] < primes[j-1] : primes[j] < ((wide)1 << bits)));
            assert(primes[j] % 8 == 1 || primes[j] % 8 == 7);
        }
        printf("%u", bits);
        for (int pass = 0; pass < PASSES; ++pass) {
            double times[2];
            for (int i = 0; i < 2; ++i) {
                int mode = (pass+i) % 2;
                clock_t begin = clock();
                for (int j = 0; j < SAMPLE; ++j)
                    results[mode][j] = indices(primes[j], mode);
                times[mode] = 1e6*(clock()-begin)/CLOCKS_PER_SEC/SAMPLE;
            }
            printf(" %.8f %.8f", times[0], times[1]);
        }
        clock_t begin = clock();
        unsigned left = verify(0, SAMPLE/2);
        unsigned right = verify(SAMPLE/2, SAMPLE);
        assert(left == SAMPLE && right == SAMPLE);
        printf(" %.8f %u %u\n", 1e6*(clock()-begin)/CLOCKS_PER_SEC/SAMPLE, left, right);
    }
    return 0;
}
