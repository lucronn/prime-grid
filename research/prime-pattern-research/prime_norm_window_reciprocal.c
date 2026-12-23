// Public-prime strike pilot. Reuse the tested 68-bit Montgomery operations.
#define SIEVE_RADIX_BITS 68
#define main near_square_reference
#include "prime_near_wide.c"
#undef main

enum { RECIPROCAL_SHIFT = 166096404 };
static wide strikes[SAMPLE];
static u64 upper_word;

static inline u64 narrow_product(u64 p, u64 neg, u64 a, u64 b) {
    wide z = (wide)a*b;
    u64 k = (u64)z*neg;
    wide correction = (wide)k*p;
    wide high = (z >> 64) + (correction >> 64) + ((u64)z != 0);
    return high >= p ? (u64)(high-p) : (u64)high;
}

static inline u64 sum_mod(u64 p, u64 a, u64 b) {
    wide z = (wide)a+b;
    return z >= p ? (u64)(z-p) : (u64)z;
}

// multiplier holds the big-endian words of 3+6*origin.
static u64 narrow_strike(u64 p) {
    u64 inv = 1;
    for (int j = 0; j < 6; ++j) inv *= 2-p*inv;
    u64 one = (-p)%p;
    u64 plus = one, minus = one;
    for (unsigned mask = 1U << 27; mask; mask >>= 1) {
        plus = narrow_product(p, -inv, plus, plus);
        minus = narrow_product(p, -inv, minus, minus);
        if (mask & RECIPROCAL_SHIFT) {
            plus = sum_mod(p, plus, plus);
            minus = (u64)(((wide)minus+((minus & 1) ? p : 0)) >> 1);
        }
    }
    u64 trace = narrow_product(p, -inv, sum_mod(p, plus, minus), 1);
    u64 factor = ((wide)one*one)%p;
    u64 start = 0;
    for (int j = 0; j < WORDS; ++j) {
        start = narrow_product(p, -inv, start, factor);
        start = sum_mod(p, start, multiplier[j]%p);
    }
    u64 total = sum_mod(p, trace, start);
    return (u64)divide_six(p, total ? p-total : 0);
}

static wide wide_strike(wide p) {
    struct modulus m = prepare(p);
    wide plus = m.one, minus = m.one;
    for (unsigned mask = 1U << 27; mask; mask >>= 1) {
        plus = mul(m, plus, plus);
        minus = mul(m, minus, minus);
        if (mask & RECIPROCAL_SHIFT) {
            plus = add(m, plus, plus);
            minus = half(m, minus);
        }
    }
    wide trace = mul(m, add(m, plus, minus), 1);
    wide factor = (32*(((wide)1 << 127)%p))%p;
    wide start = 0;
    for (int j = 0; j < WORDS; ++j)
        start = add(m, mul(m, start, factor), multiplier[j]);
    wide total = add(m, start, trace);
    return divide_six(p, total ? p-total : 0);
}

static inline wide lazy_product(struct modulus m, wide a, wide b) {
    const wide mask = ((wide)1 << 74)-1;
    wide k = (a*b*m.negative_inverse) & mask;
    wide high = high_product(a, b)+high_product(k, m.p)+((u64)(a*b) != 0);
    return high >> 10;
}

static wide deferred_strike(wide p) {
    assert(p > ((wide)1 << 64) && p < ((wide)1 << 68));
    struct modulus m = prepare(p);
    wide plus = ((wide)1 << 74)%p;
    wide minus = plus;
    for (unsigned mask = 1U << 27; mask; mask >>= 1) {
        plus = lazy_product(m, plus, plus);
        minus = lazy_product(m, minus, minus);
        if (mask & RECIPROCAL_SHIFT) {
            plus *= 2;
            minus = half(m, minus);
        }
    }
    wide trace = lazy_product(m, plus+minus, 1);
    wide factor = (2048*(((wide)1 << 127)%p))%p;
    wide start = 0;
    for (int j = 0; j < WORDS; ++j)
        start = lazy_product(m, start, factor)+multiplier[j];
    wide total = start+trace;
    if (total >= 2*p) total -= 2*p;
    if (total >= p) total -= p;
    assert(total < p);
    return divide_six(p, total ? p-total : 0);
}

// Divide the big-endian input by 2^(64*words) modulo p.
static inline wide strip_limbs(wide p, u64 neg, const u64 *limbs, int words, u64 high) {
    wide carry = 0;
    for (int j = words-1; j >= 0; --j) {
        wide z = carry+limbs[j];
        u64 k = (u64)z*neg;
        carry = (z >> 64)+high_product(k, p)+((u64)z != 0);
    }
    carry += high;
    if (carry >= 2*p) carry -= 2*p;
    if (carry >= p) carry -= p;
    return carry;
}

enum { LOWER_POWER = RECIPROCAL_SHIFT-2048, UPPER_POWER = RECIPROCAL_SHIFT+2048 };
_Static_assert((LOWER_POWER >> 21) == 79 && (UPPER_POWER >> 21) == 79, "power prefix");

static inline u64 negative_inverse(u64 p) {
    u64 inv = 1;
    for (int j = 0; j < 6; ++j) inv *= 2-p*inv;
    return -inv;
}

static inline u64 transposed_narrow(u64 p, u64 neg, const u64 *limbs, int words, u64 high) {
    u64 plus = ((((wide)1 << 127)%p) << 16)%p;
    u64 minus = (u64)((1+(wide)(neg&32767)*p) >> 15);
    for (unsigned mask = 1U << 20; mask; mask >>= 1) {
        plus = narrow_product(p, neg, plus, plus);
        minus = narrow_product(p, neg, minus, minus);
        if (mask & (RECIPROCAL_SHIFT-64*words)) plus = sum_mod(p, plus, plus);
        if (mask & (RECIPROCAL_SHIFT+64*words)) minus = (u64)(((wide)minus+((minus & 1) ? p : 0)) >> 1);
    }
    u64 trace = narrow_product(p, neg, sum_mod(p, plus, minus), 1);
    u64 start = (u64)strip_limbs(p, neg, limbs, words, high);
    u64 total = sum_mod(p, trace, start);
    return (u64)divide_six(p, total ? p-total : 0);
}

static inline wide transposed_wide(struct modulus m, const u64 *limbs, int words, u64 high) {
    wide p = m.p;
    wide plus = ((((wide)1 << 127)%p) << 26)%p;
    wide minus = (1+(m.negative_inverse&31)*p) >> 5;
    for (unsigned mask = 1U << 20; mask; mask >>= 1) {
        plus = lazy_product(m, plus, plus);
        minus = lazy_product(m, minus, minus);
        if (mask & (RECIPROCAL_SHIFT-64*words)) plus *= 2;
        if (mask & (RECIPROCAL_SHIFT+64*words)) minus = half(m, minus);
    }
    wide trace = lazy_product(m, plus+minus, 1);
    wide total = trace+strip_limbs(p, (u64)m.negative_inverse, limbs, words, high);
    if (total >= p) total -= p;
    assert(total < p);
    return divide_six(p, total ? p-total : 0);
}

static wide fixed_strike(wide p) {
    if (p >> 64) return transposed_wide(prepare(p), multiplier, WORDS, upper_word);
    return transposed_narrow((u64)p, negative_inverse((u64)p), multiplier, WORDS, upper_word);
}

#ifndef RECIPROCAL_MAIN
#define RECIPROCAL_MAIN main
#endif
int RECIPROCAL_MAIN(void) {
    unsigned count, variant;
    while (scanf("%u %u", &count, &variant) == 2) {
        assert(count && count <= SAMPLE && variant <= 2);
        unsigned compare = variant == 1;
        if (variant == 2 && scanf("%" SCNu64, &upper_word) != 1) return 1;
        assert(upper_word < 6);
        for (int j = 0; j < WORDS; ++j)
            if (scanf("%" SCNu64, &multiplier[j]) != 1) return 1;
        for (unsigned i = 0; i < count; ++i) {
            u64 high, low;
            if (scanf("%" SCNu64 " %" SCNu64, &high, &low) != 2) return 1;
            primes[i] = ((wide)high << 64)+low;
            assert(primes[i] >= 5 && primes[i] < radix && primes[i]%2 && primes[i]%3);
        }
        for (int pass = 0; pass < (variant ? 7 : PASSES); ++pass) {
            double times[2];
            for (unsigned mode = 0; mode <= compare; ++mode) {
                unsigned lazy = (mode+pass) & compare;
                clock_t before = clock();
                for (unsigned i = 0; i < count; ++i) {
                    wide p = primes[i];
                    if (variant == 2)
                        strikes[i] = fixed_strike(p);
                    else if (lazy) results[0][i].first = deferred_strike(p);
                    else strikes[i] = p >> 64 ? wide_strike(p) : narrow_strike((u64)p);
                }
                times[lazy] = 1e6*(clock()-before)/count/CLOCKS_PER_SEC;
            }
            printf(" %.8f", times[0]);
            if (compare) printf(" %.8f", times[1]);
        }
        putchar('\n');
        for (unsigned i = 0; i < count; ++i) {
            assert(strikes[i] < primes[i]);
            assert(!compare || strikes[i] == results[0][i].first);
            if (variant == 2) {
                struct modulus m = prepare(primes[i]);
                print_wide(strip_limbs(primes[i], (u64)m.negative_inverse,
                                       multiplier, WORDS, upper_word));
            }
            print_wide(strikes[i]);
            putchar('\n');
        }
    }
    return 0;
}

