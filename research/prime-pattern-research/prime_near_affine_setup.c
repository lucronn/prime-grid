// Timed public sieve-prime setup for a wrapped near-square progression.
#include <inttypes.h>
#include <stdio.h>
#include <time.h>

#include "prime_two_roots.h"

enum { LIMBS = 32, PANEL = 512, PASSES = 7 };
static const wide modulus = (wide)1 << 64;

struct minimum {
    u64 index;
    u64 value;
};

struct division {
    u64 top;
    u64 residue;
};

struct setup {
    u64 roots[2];
    struct division line[3];
    struct minimum minima[4];
};

static u64 start[LIMBS], stride[LIMBS], primes[PANEL];
static struct setup results[PANEL];

static struct division top_word(const u64 *words, u64 root, u64 p, u64 inverse) {
    // Solve p*y = x-root modulo 2^2040, from the least significant limb up.
    u64 carry = root, previous = 0;
    for (int j = 0; j < LIMBS; ++j) {
        u64 digit = (words[j]-carry)*inverse;
        unsigned bits = j == LIMBS-1 ? 56 : 64;
        if (bits == 56) digit &= (UINT64_C(1) << 56)-1;
        wide next = (wide)p*digit+carry-words[j];
        assert((next & (((wide)1 << bits)-1)) == 0);
        carry = next >> bits;
        assert(carry <= p);
        if (bits == 56) {
            u64 high = (digit << 8)+(previous >> 56);
            return (struct division){high, carry && carry < p ? p-carry : 0};
        }
        previous = digit;
    }
    assert(0);
    return (struct division){0, 0};
}

static struct minimum least(u64 a, u64 d, wide m, u64 length) {
    if (length == 1 || !d) return (struct minimum){0, a};
    if (d > m/2) {
        u64 last = (a+(wide)(length-1)*d) % m;
        struct minimum back = least(last, m-d, m, length);
        return (struct minimum){length-1-back.index, back.value};
    }
    u64 wraps = (a+(wide)(length-1)*d)/m;
    if (!wraps) return (struct minimum){0, a};
    assert(wraps <= length/2);
    u64 offset = (d-(m-a)%d)%d;
    u64 step = (d-m%d)%d;
    struct minimum after = least(offset, step, d, wraps);
    if (a <= after.value) return (struct minimum){0, a};
    u64 i = ((after.index+1)*m-a+after.value)/d;
    return (struct minimum){i, after.value};
}

static struct setup prepare(u64 p, u64 n) {
    u64 inverse = 1;
    for (int j = 0; j < 6; ++j) inverse *= 2-p*inverse;
    struct modulus m = {p, -inverse, modulus % p};
    u64 shift = mul(m, power(m, half_mod(m, m.one), 166094356), 1);
    u64 magnitude = mul(m, sqrt_two(m), shift);
    u64 high = mul(m, power(m, twice(m, m.one), 2045), 1);
    u64 base = (7*(wide)high+3+shift) % p;
    u64 inv6 = ((wide)(6-p%6)*p+1)/6;
    struct setup out;
    out.line[2] = top_word(stride, 0, p, inverse);
    u64 slope = out.line[2].top | 1;
    u64 adjust = (out.line[2].top & 1) ? n-1 : 0;
    out.minima[0] = least(slope, slope, modulus, n-1);
    out.minima[1] = least(-slope, -slope, modulus, n-1);
    for (int j = 0; j < 2; ++j) {
        u64 r = j ? p-magnitude : magnitude;
        u64 diff = r >= base ? r-base : p-(base-r);
        out.roots[j] = (wide)diff*inv6 % p;
        out.line[j] = top_word(start, out.roots[j], p, inverse);
        out.minima[2+j] = least(out.line[j].top+adjust, slope, modulus, n);
    }
    return out;
}

int main(void) {
    u64 n;
    while (scanf("%" SCNu64, &n) == 1) {
        assert(n >= 2 && n <= (1u << 24));
        for (int j = 0; j < LIMBS; ++j) {
            if (scanf("%" SCNu64 " %" SCNu64, &start[j], &stride[j]) != 2) return 1;
        }
        assert((stride[0] & 1) && (start[31] >> 56) == 0 && (stride[31] >> 56) == 0);
        for (int i = 0; i < PANEL; ++i) {
            if (scanf("%" SCNu64, &primes[i]) != 1) return 1;
            assert(primes[i] < (UINT64_C(1) << 62));
            assert(primes[i] % 8 == 1 || primes[i] % 8 == 7);
        }
        for (int pass = 0; pass < PASSES; ++pass) {
            clock_t begin = clock();
            for (int i = 0; i < PANEL; ++i) results[i] = prepare(primes[i], n);
            printf(" %.8f", 1e6*(clock()-begin)/CLOCKS_PER_SEC/PANEL);
        }
        putchar('\n');
        for (int i = 0; i < PANEL; ++i) {
            struct setup *r = &results[i];
            printf("%" PRIu64 " %" PRIu64, r->roots[0], r->roots[1]);
            for (int j = 0; j < 3; ++j)
                printf(" %" PRIu64 " %" PRIu64, r->line[j].top, r->line[j].residue);
            for (int j = 0; j < 4; ++j)
                printf(" %" PRIu64 " %" PRIu64, r->minima[j].index, r->minima[j].value);
            putchar('\n');
        }
    }
    return 0;
}
