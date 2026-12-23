// Sampled sieve cost and prefix count for the sparse opposite-trace family.
#include <assert.h>
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include <time.h>

#include "prime_two_roots.h"

enum { K = 166096402, W = 2048, D = K-W, SLOTS = 1 << 26,
       SPAN = 1 << 21, BASE = 5931642, WORDS = 32 };
static unsigned char base_flags[BASE], composite[SPAN/2];
static uint32_t primes[420000], count;
static u64 removed[SLOTS/64], origin[WORDS];

struct roots {
    u64 p, first, second;
};

static struct roots active[SPAN/4];

static double cpu(void) {
    return (double)clock()/CLOCKS_PER_SEC;
}

static void initialize(void) {
    for (uint32_t p = 3; p < BASE; p += 2) {
        if (base_flags[p]) continue;
        assert(count < sizeof(primes)/sizeof(primes[0]));
        primes[count++] = p;
        for (u64 j = (u64)p*p; j < BASE; j += 2*p) base_flags[j] = 1;
    }
    assert((u64)BASE*BASE > ((u64)1 << 45));
    // Fixed pilot start. The proof samples the entire interval uniformly.
    u64 x = 20261219;
    for (int i = 0; i < WORDS; ++i) {
        x = x*UINT64_C(6364136223846793005)+1;
        origin[i] = x;
    }
    origin[0] >>= 8;
}

static size_t segment(u64 start) {
    memset(composite, 0, sizeof(composite));
    for (unsigned j = 0; j < count; ++j) {
        u64 p = primes[j];
        if (p*p >= start+SPAN) break;
        u64 first = (start+p-1)/p*p;
        if (first < p*p) first = p*p;
        if (!(first & 1)) first += p;
        for (u64 i = (first-start)/2; i < SPAN/2; i += p) composite[i] = 1;
    }
    size_t size = 0;
    for (unsigned i = 0; i < SPAN/2; ++i) {
        u64 p = start+2*i+1;
        if (p > 3 && !composite[i] && (p%8 == 1 || p%8 == 7))
            active[size++].p = p;
    }
    return size;
}

static void density(void) {
    u64 prod = (u64)1 << 61;
    u64 mass = 0, total = 0;
    for (u64 start = 0; start < ((u64)1 << 26); start += SPAN) {
        size_t size = segment(start);
        total += size;
        for (size_t j = 0; j < size; ++j) {
            u64 p = active[j].p;
            prod -= (2*prod+p-1)/p;
            mass += (((u64)1 << 59)+p-1)/p;
        }
    }
    printf("TF26 count, lower product *2^61, upper mass *2^58: %" PRIu64
           " %" PRIu64 " %" PRIu64 "\n", total, prod, mass);
    assert(total == 1978665);
    assert(prod == UINT64_C(265801708855961769));
    assert(mass == UINT64_C(602572685212723356));
}

static u64 start_mod(u64 p) {
    u64 value = 0;
    for (int i = 0; i < WORDS; ++i)
        value = (((wide)value << 64)+origin[i]) % p;
    return value;
}

static void make_roots(struct roots *r) {
    u64 p = r->p, inverse = 1;
    for (int i = 0; i < 6; ++i) inverse *= 2-p*inverse;
    struct modulus m = {p, -inverse, ((wide)1 << 64) % p};
    u64 root = sqrt_two(m);
    u64 scale = power(m, twice(m, m.one), W+2);
    u64 half = (m.one+(m.one & 1)*p)/2;
    u64 shift = mul(m, power(m, half, D-1), 1);
    u64 magnitude = mul(m, mul(m, root, scale), 1);
    u64 base = (shift+9+18*start_mod(p)) % p;
    u64 div = 1;
    while ((div*p+1) % 18) ++div;
    u64 inv18 = (div*p+1)/18;
    r->first = (wide)(magnitude+p-base)*inv18 % p;
    r->second = (wide)(2*p-magnitude-base)*inv18 % p;
}

static u64 direct_power(unsigned exponent, u64 p) {
    u64 value = 1;
    for (unsigned bit = 1u << 28; bit; bit >>= 1)
        value = ((wide)value*value << !!(bit & exponent)) % p;
    return value;
}

static void verify(const struct roots *r) {
    u64 p = r->p;
    assert(r->first < p && r->second < p && r->first != r->second);
    u64 a = direct_power(2*K+3, p);
    u64 scale = direct_power(D-1, p);
    // Accumulate the origin in base 256 independently.
    u64 start = 0;
    for (int i = 0; i < WORDS; ++i)
        for (int shift = 56; shift >= 0; shift -= 8)
            start = (start*256+((origin[i] >> shift) & 255)) % p;
    for (int i = 0; i < 2; ++i) {
        u64 b = 9+18*(start+(i ? r->second : r->first));
        u64 w = ((wide)scale*b+1) % p;
        assert((wide)w*w % p == a);
    }
}

static void sample(unsigned bits) {
    memset(removed, 0, sizeof(removed));
    double begin = cpu();
    size_t size = segment(((u64)1 << bits)-SPAN);
    double sieved = cpu();
    for (size_t j = 0; j < size; ++j) make_roots(&active[j]);
    double rooted = cpu();
    u64 hits = 0;
    for (size_t j = 0; j < size; ++j) {
        const struct roots *r = &active[j];
        for (int b = 0; b < 2; ++b)
            for (u64 i = b ? r->second : r->first; i < SLOTS; i += r->p) {
                removed[i/64] |= (u64)1 << (i%64);
                ++hits;
            }
    }
    double applied = cpu();
    unsigned population = 0;
    for (unsigned i = 0; i < SLOTS/64; ++i) population += __builtin_popcountll(removed[i]);
    assert(population <= hits);
    for (size_t j = 0; j < size; ++j) verify(&active[j]);
    printf("TF%u active %zu hits %" PRIu64 " cleared %u, CPU s segment %.6f"
           " roots %.6f strikes %.6f verification %.6f, us/active %.5f\n",
           bits, size, hits, population, sieved-begin, rooted-sieved,
           applied-rooted, cpu()-applied, 1e6*(rooted-sieved)/size);
}

int main(void) {
    double start = cpu();
    initialize();
    double ready = cpu();
    density();
    printf("Base CPU %.6f, census %.6f\n", ready-start, cpu()-ready);
    sample(25);
    sample(36);
    sample(45);
    return 0;
}
