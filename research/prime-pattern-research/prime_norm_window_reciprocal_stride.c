// Matched public-prime strike timings for the two reciprocal progressions.
#define RECIPROCAL_MAIN fixed_reference
#include "prime_norm_window_reciprocal.c"
#include <string.h>

enum { SHORT_WORDS = 6, PAIRS = 11 };
static u64 start[SHORT_WORDS], step[SHORT_WORDS];

// Extended Euclid. Once both remainders fit a machine word the remaining
// quotients use native division. Absolute coefficients never exceed p.
static inline wide inverse(wide p, wide divisor) {
    wide x = p, y = divisor;
    __int128 first = 0, second = 1;
    while (y) {
        wide quotient = x >> 64 ? x/y : (u64)x/(u64)y;
        wide remainder = x-quotient*y;
        __int128 next = first-(__int128)quotient*second;
        x = y;
        y = remainder;
        first = second;
        second = next;
    }
    assert(x == 1);
    return first < 0 ? (wide)(first+(__int128)p) : (wide)first;
}

// p denotes no strike, p+1 denotes every index. A unique residue may
// still be outside the finite block, just as for the fixed progression.
static wide short_strike(wide p) {
    if (!(p >> 64)) {
        u64 neg = negative_inverse((u64)p);
        u64 num = transposed_narrow((u64)p, neg, start, SHORT_WORDS, 0);
        u64 den = (u64)strip_limbs(p, neg, step, SHORT_WORDS, 0);
        if (!den) return p+(!num);
        return (num*inverse(p, den))%p;
    }
    struct modulus m = prepare(p);
    wide num = transposed_wide(m, start, SHORT_WORDS, 0);
    wide den = strip_limbs(p, (u64)m.negative_inverse, step, SHORT_WORDS, 0);
    if (!den) return p+(!num);
    wide squared_radix = ((((wide)1 << 127)%p) << 9)%p;
    return mul(m, mul(m, num, inverse(p, den)), squared_radix);
}

// Untimed fixture generation. Only odd candidates are supplied. Sieve
// successive odd segments and reject at the first prime dividing a.
static int rough(void) {
    enum { WIDTH = 65536, LIMIT = 1U << 27 };
    unsigned char composite[WIDTH];
    assert(step[SHORT_WORDS-1] & 1);
    for (unsigned lo = 1; lo < LIMIT; lo += 2*WIDTH) {
        unsigned hi = lo+2*WIDTH;
        memset(composite, 0, sizeof(composite));
        for (unsigned d = 3; d*d < hi; d += 2) {
            unsigned k = d*d;
            if (k < lo) k += (lo-k+2*d-1)/(2*d)*(2*d);
            for (; k < hi; k += 2*d) composite[(k-lo)/2] = 1;
        }
        for (unsigned j = lo == 1; j < WIDTH; ++j) {
            if (composite[j]) continue;
            unsigned p = lo+2*j;
            u64 rem = 0;
            for (int i = 0; i < SHORT_WORDS; ++i) {
                rem = ((rem << 32)+(step[i] >> 32))%p;
                rem = ((rem << 32)+(uint32_t)step[i])%p;
            }
            if (!rem) return 0;
        }
    }
    return 1;
}

static int read_limbs(u64 *dst, int words) {
    for (int i = 0; i < words; ++i)
        if (scanf("%" SCNu64, &dst[i]) != 1) return 0;
    return 1;
}

int main(int argc, char **argv) {
    if (argc == 2 && !strcmp(argv[1], "--choose")) {
        for (unsigned i = 0; read_limbs(step, SHORT_WORDS); ++i)
            if (rough()) {
                printf("%u\n", i);
                return 0;
            }
        return 1;
    }
    unsigned count;
    while (scanf("%u", &count) == 1) {
        assert(count && count <= SAMPLE);
        if (!read_limbs(&upper_word, 1) || !read_limbs(multiplier, WORDS)
            || !read_limbs(start, SHORT_WORDS) || !read_limbs(step, SHORT_WORDS)) return 1;
        assert(upper_word < 6);
        for (unsigned i = 0; i < count; ++i) {
            u64 high, low;
            if (scanf("%" SCNu64 " %" SCNu64, &high, &low) != 2) return 1;
            primes[i] = ((wide)high << 64)+low;
            assert(primes[i] >= 5 && primes[i] < radix && primes[i]%2 && primes[i]%3);
        }
        for (int pass = 0; pass < PAIRS; ++pass) {
            double ns[2];
            for (int order = 0; order < 2; ++order) {
                int mode = (order+pass)%2;
                clock_t before = clock();
                if (mode) {
                    for (unsigned i = 0; i < count; ++i)
                        strikes[i] = short_strike(primes[i]);
                } else {
                    for (unsigned i = 0; i < count; ++i)
                        results[0][i].first = fixed_strike(primes[i]);
                }
                ns[mode] = 1e9*(clock()-before)/CLOCKS_PER_SEC/count;
            }
            printf(" %.5f %.5f", ns[0], ns[1]);
        }
        putchar('\n');
        for (unsigned i = 0; i < count; ++i) {
            print_wide(results[0][i].first);
            print_wide(strikes[i]);
            putchar('\n');
        }
    }
    return 0;
}
