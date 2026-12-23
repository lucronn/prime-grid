#ifndef PRIME_TWO_ROOTS_H
#define PRIME_TWO_ROOTS_H

#include <assert.h>
#include <stdint.h>

typedef uint64_t u64;
typedef __uint128_t wide;

struct modulus {
    u64 p, negative_inverse, one;
};

// Montgomery arithmetic for odd word-size primes, all inputs reduced.
static inline u64 mul(struct modulus m, u64 a, u64 b) {
    wide t = (wide)a*b;
    u64 k = (u64)t*m.negative_inverse;
    wide sum = t+(wide)k*m.p;
    u64 value = sum >> 64;
    // A carry past bit 127 contributes one radix to the quotient.
    return sum < t || value >= m.p ? value-m.p : value;
}

static inline u64 add_mod(struct modulus m, u64 a, u64 b) {
    u64 sum = a+b;
    return sum < a || sum >= m.p ? sum-m.p : sum;
}

static inline u64 half_mod(struct modulus m, u64 x) {
    return (x >> 1) + ((x & 1) ? (m.p >> 1)+1 : 0);
}

static inline u64 twice(struct modulus m, u64 x) {
    return add_mod(m, x, x);
}

static u64 power(struct modulus m, u64 a, u64 exponent) {
    u64 result = m.one;
    while (exponent) {
        if (exponent & 1) result = mul(m, result, a);
        a = mul(m, a, a);
        exponent >>= 1;
    }
    return result;
}

static u64 sqrt_two(struct modulus m) {
    u64 two = twice(m, m.one);
    if (m.p%8 == 7) return power(m, two, m.p/4+1);
    unsigned e = __builtin_ctzll(m.p-1);
    u64 q = m.p >> e;
    u64 root = power(m, two, (q+1)/2);
    u64 check = mul(m, root, root);
    if (check == two) return root;
    // Find a generator of the 2-part by projecting odd bases.
    u64 generator = 0;
    for (u64 a = 3; !generator; a += 2) {
        u64 v = power(m, (wide)a*m.one % m.p, q);
        u64 test = v;
        for (unsigned j = 1; j < e; ++j) test = mul(m, test, test);
        if (test != m.one) generator = v;
    }
    u64 ratio = half_mod(m, check);
    while (ratio != m.one) {
        u64 test = ratio;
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

#endif
