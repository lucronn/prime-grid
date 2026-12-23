// Timed strike indices for public primes in the wide near-square bands.
#include <assert.h>
#include <inttypes.h>
#include <stdio.h>
#include <time.h>

typedef uint64_t u64;
typedef __uint128_t wide;

enum { DIGIT_SHIFT = 166094356, WORDS = 32, SAMPLE = 2048, PASSES = 5 };
#ifndef SIEVE_RADIX_BITS
#define SIEVE_RADIX_BITS 66
#endif
_Static_assert(SIEVE_RADIX_BITS == 66 || SIEVE_RADIX_BITS == 68, "unsupported width");
static const wide radix = (wide)1 << SIEVE_RADIX_BITS;
static u64 multiplier[WORDS];
static wide primes[SAMPLE];

struct modulus {
    wide p, negative_inverse, one;
};

struct pair {
    wide first, second;
};

static struct pair results[2][SAMPLE];

static void initialize(void) {
    u64 x = 20261219;
    for (int j = 0; j < WORDS; ++j) {
        x = x*UINT64_C(6364136223846793005)+1;
        multiplier[j] = x;
    }
    multiplier[0] >>= 8;
    u64 carry = 3;
    for (int j = WORDS-1; j >= 0; --j) {
        wide value = 6*(wide)multiplier[j]+carry;
        multiplier[j] = (u64)value;
        carry = value >> 64;
    }
    assert(!carry && multiplier[0] < (UINT64_C(1) << 61));
    multiplier[0] += UINT64_C(7) << 61;
}

static inline wide high_product(wide a, wide b) {
    wide low_product = (wide)(u64)a*(u64)b;
    return (low_product >> 64) + (a >> 64)*b + (b >> 64)*(u64)a;
}

static inline wide mul(struct modulus m, wide a, wide b) {
    // Only the bits below the radix are needed for k.
    wide k = (a*b*m.negative_inverse) & (radix-1);
    wide high = high_product(a, b) + high_product(k, m.p) + ((u64)(a*b) != 0);
    wide value = high >> (SIEVE_RADIX_BITS-64);
    return value >= m.p ? value-m.p : value;
}

static inline wide add(struct modulus m, wide a, wide b) {
    wide sum = a+b;
    return sum >= m.p ? sum-m.p : sum;
}

static inline wide half(struct modulus m, wide a) {
    return (a + ((a & 1) ? m.p : 0)) >> 1;
}

static struct modulus prepare(wide p) {
    wide inverse = 1;
    for (int j = 0; j < 7; ++j) inverse *= 2-p*inverse;
    return (struct modulus){p, -inverse, radix % p};
}

static wide power(struct modulus m, wide a, wide exponent) {
    wide result = m.one;
    while (exponent) {
        if (exponent & 1) result = mul(m, result, a);
        a = mul(m, a, a);
        exponent >>= 1;
    }
    return result;
}

static wide power_two(struct modulus m, wide exponent, int reciprocal, int fast) {
    if (!fast)
        return power(m, reciprocal ? half(m, m.one) : add(m, m.one, m.one), exponent);
    wide result = m.one;
    for (wide bit = (wide)1 << (SIEVE_RADIX_BITS-2); bit; bit >>= 1) {
        if (bit > exponent) continue;
        result = mul(m, result, result);
        if (exponent & bit)
            result = reciprocal ? half(m, result) : add(m, result, result);
    }
    return result;
}

static wide sqrt_two(struct modulus m, int fast) {
    if (m.p % 8 == 7) return power_two(m, (m.p+1)/4, 0, fast);
    wide two = add(m, m.one, m.one);
    u64 low = (u64)(m.p-1);
    unsigned e = low ? __builtin_ctzll(low) : 64 + __builtin_ctzll((u64)(m.p >> 64));
    wide q = m.p >> e;
    wide root = power_two(m, (q+1)/2, 0, fast);
    wide ratio = half(m, mul(m, root, root));
    if (ratio == m.one) return root;
    wide generator = 0;
    for (wide base = add(m, two, m.one); !generator; base = add(m, base, two)) {
        wide v = power(m, base, q);
        wide test = v;
        for (unsigned j = 1; j < e; ++j) test = mul(m, test, test);
        if (test == m.p-m.one) generator = v;
    }
    while (ratio != m.one) {
        wide test = ratio;
        unsigned order = 0;
        while (test != m.one) {
            test = mul(m, test, test);
            ++order;
        }
        assert(order < e);
        for (unsigned j = order+1; j < e; ++j) generator = mul(m, generator, generator);
        root = mul(m, root, generator);
        generator = mul(m, generator, generator);
        ratio = mul(m, ratio, generator);
        e = order;
    }
    return root;
}

static wide divide_six(wide p, wide x) {
    unsigned k = (6-(unsigned)(p%6)*(unsigned)(x%6)%6)%6;
    return (x+k*p)/6;
}

static struct pair indices(wide p, int fast) {
    struct modulus m = prepare(p);
    wide root = sqrt_two(m, fast);
    wide shift = mul(m, power_two(m, DIGIT_SHIFT, 1, fast), 1);
    wide magnitude = mul(m, root, shift);
    wide scale = (wide)1 << (SIEVE_RADIX_BITS+64-127);
    wide factor = (scale*(((wide)1 << 127) % p)) % p;
    wide start = 0;
    for (int j = 0; j < WORDS; ++j)
        start = add(m, mul(m, start, factor), multiplier[j]);
    wide base = add(m, start, shift);
    wide first = magnitude >= base ? magnitude-base : p+magnitude-base;
    wide second = p-magnitude >= base ? p-magnitude-base : 2*p-magnitude-base;
    return (struct pair){divide_six(p, first), divide_six(p, second)};
}

static void print_wide(wide value) {
    printf(" %" PRIx64 "%016" PRIx64, (u64)(value >> 64), (u64)value);
}

int main(void) {
    initialize();
    unsigned count, timed;
    while (scanf("%u %u", &count, &timed) == 2) {
        assert(count > 0 && count <= SAMPLE && timed <= 1);
        for (unsigned i = 0; i < count; ++i) {
            u64 high, low;
            if (scanf("%" SCNu64 " %" SCNu64, &high, &low) != 2) return 1;
            wide p = ((wide)high << 64)+low;
            assert(high > 0 && p < radix && (p%8 == 1 || p%8 == 7));
            primes[i] = p;
        }
        for (int pass = 0; pass < (timed ? PASSES : 1); ++pass) {
            double times[2];
            for (int k = 0; k < 2; ++k) {
                int mode = (k+pass)%2;
                clock_t begin = clock();
                for (unsigned i = 0; i < count; ++i)
                    results[mode][i] = indices(primes[i], mode);
                times[mode] = 1e6*(clock()-begin)/CLOCKS_PER_SEC/count;
            }
            printf(" %.8f %.8f", times[0], times[1]);
        }
        putchar('\n');
        for (unsigned i = 0; i < count; ++i) {
            wide p = primes[i];
            struct modulus m = prepare(p);
            struct pair r = results[0][i];
            assert(r.first == results[1][i].first && r.second == results[1][i].second);
            assert(r.first < p && r.second < p && r.first != r.second);
            assert(mul(m, 0, p-1) == 0 && mul(m, m.one, p-1) == p-1);
            print_wide(r.first);
            print_wide(r.second);
            print_wide(mul(m, p-1, p-1));
            putchar('\n');
        }
    }
    return 0;
}
