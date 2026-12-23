/* Tiny controls for the dense Euler proof. Only the scalar component is timed. */
#include <assert.h>
#include <gmp.h>
#include <inttypes.h>
#include <stdint.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <time.h>

typedef mp_limb_t limb;
typedef __uint128_t wide;
_Static_assert(GMP_NUMB_BITS == 64 && sizeof(limb) == 8, "64-bit GMP limbs required");
enum { MAX = 16384, POOL = 16, WIDTH = 512 };
enum method { ADDS, BINARY, FIXED, SLIDING, GREEDY, METHODS };
static const char *names[] = {"adds", "bit", "fixed", "slide", "greedy"};
static limb mod[MAX], input[POOL][MAX], output[MAX], scratch[MAX];
static unsigned bits[WIDTH];
static uint64_t state = UINT64_C(0xdd3b6e2924bb82c7);
static volatile limb sink;

static uint64_t cpu_ns(void) {
    struct timespec t;
    if (clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &t) != 0) abort();
    return (uint64_t)t.tv_sec*1000000000+t.tv_nsec;
}

static limb random_limb(void) {
    state ^= state << 13;
    state ^= state >> 7;
    state ^= state << 17;
    return state;
}

static limb head(const limb *x, int n, unsigned shift) {
    limb high = x[n-1] << shift;
    return shift ? high | (x[n-2] >> (64-shift)) : high;
}

/* Return 0, 1 or 2 for no correction, ordinary subtraction or top borrow. */
static int lower(const limb *x, int n, limb a) {
    unsigned shift = __builtin_clzl(mod[n-1]);
    limb m = head(mod, n, shift);
    limb q = (wide)a*head(x, n, shift)/((wide)m+1);
    limb d = q;
    for (int i = 0; i < n; ++i) {
        wide z = (wide)a*x[i]+(wide)q*(~mod[i])+d;
        output[i] = (limb)z;
        d = z >> 64;
    }
    assert(d == q || d == q+1);
    if (d == q && mpn_cmp(output, mod, n) < 0) return 0;
    limb borrow = mpn_sub_n(output, output, mod, n);
    assert(borrow == d-q);
    return 1+borrow;
}

static int upper(const limb *x, int n, limb a) {
    unsigned shift = __builtin_clzl(mod[n-1]);
    limb m = head(mod, n, shift);
    limb q = (wide)a*((wide)head(x, n, shift)+1)/m;
    limb top = mpn_mul_1(output, x, n, a);
    limb used = mpn_submul_1(output, mod, n, q);
    if (used == top) return 0;
    assert(used == top+1);
    limb carry = mpn_add_n(output, output, mod, n);
    assert(carry == 1);
    return 1;
}

static int add(limb *out, const limb *x, const limb *y, int n) {
    limb carry = mpn_add_n(out, x, y, n);
    if (!carry && mpn_cmp(out, mod, n) < 0) return 0;
    limb borrow = mpn_sub_n(out, out, mod, n);
    assert(carry == borrow);
    return 1;
}

static int apply(const limb *x, int n, int base, limb scalar, enum method method) {
    if (method != ADDS)
        return base == 3 ? lower(x, n, scalar) : upper(x, n, scalar);
    assert(scalar == (limb)base);
    int reductions = add(scratch, x, x, n);
    reductions += add(output, scratch, x, n);
    if (base == 6) reductions += add(output, output, output, n);
    return reductions;
}

static int limit(int base, enum method method) {
    if (method == GREEDY) return base == 3 ? 39 : 23;
    return method == FIXED || method == SLIDING ? 15 : 1;
}

static int digit(int *at, int end, int cap, enum method method) {
    int start = *at;
    int d = bits[(*at)++];
    if (method == FIXED) {
        while (*at < end && *at-start < 4) d = 2*d+bits[(*at)++];
    } else if (d) {
        while (*at < end && 2*d+(int)bits[*at] <= cap)
            d = 2*d+bits[(*at)++];
    }
    return d;
}

static void read_words(mpz_t z, const limb *x, int n) {
    mpz_import(z, n, -1, sizeof(limb), 0, 0, x);
}

static void write_words(limb *out, int n, const mpz_t z) {
    size_t size;
    assert(mpz_sgn(z) >= 0 && mpz_size(z) <= (size_t)n);
    memset(out, 0, n*sizeof(*out));
    mpz_export(out, &size, -1, sizeof(*out), 0, 0, z);
}

static void compare(const limb *x, int n, limb a) {
    mpz_t z, m, y;
    mpz_inits(z, m, y, NULL);
    read_words(z, x, n);
    read_words(m, mod, n);
    assert(mpz_cmp(z, m) < 0);
    mpz_mul_ui(z, z, a);
    mpz_mod(z, z, m);
    read_words(y, output, n);
    assert(mpz_cmp(z, y) == 0);
    mpz_clears(z, m, y, NULL);
}

static void edges(void) {
    mpz_t m, x;
    mpz_inits(m, x, NULL);
    int total = 0, low = 0, high = 0, top = 0;
    const limb scalars[] = {1, 3, 6, 4052555153018976267UL, (1UL<<62)-1};
    for (int width = 1; width <= 64; ++width) {
        for (int n = 2; n <= 5; ++n) {
            mpz_set_ui(m, 1);
            mpz_mul_2exp(m, m, (n-1)*64+width);
            mpz_sub_ui(m, m, n == 2 ? 1 : random_limb() | 1);
            write_words(mod, n, m);
            for (size_t j = 0; j < sizeof(scalars)/sizeof(*scalars); ++j) {
                limb a = scalars[j];
                for (int trial = 0; trial < 9; ++trial) {
                    if (trial < 2) mpz_set_ui(x, trial);
                    else if (trial == 2) mpz_sub_ui(x, m, 1);
                    else {
                        limb index = trial < 6 ? 1 : a-1;
                        mpz_mul_ui(x, m, index);
                        mpz_cdiv_q_ui(x, x, a);
                        mpz_add_ui(x, x, (trial-3)%3);
                        mpz_sub_ui(x, x, 1);
                        if (mpz_sgn(x) < 0 || mpz_cmp(x, m) >= 0) continue;
                    }
                    write_words(input[0], n, x);
                    int correction = lower(input[0], n, a);
                    low += correction != 0;
                    top += correction == 2;
                    compare(input[0], n, a);
                    high += upper(input[0], n, a);
                    compare(input[0], n, a);
                    total++;
                }
            }
        }
    }
    assert(top && low && high);
    printf("edge pairs %d, omitted lower/upper failures %d %d, top %d\n",
           total, low, high, top);
    mpz_clears(m, x, NULL);
}

/* Execute actual powers with GMP squares, including both end fragments. */
static void powers(void) {
    mpz_t m, e, value, ref;
    mpz_inits(m, e, value, ref, NULL);
    int checks = 0;
    for (int j = 0; j < 36; ++j) {
        int a = 65+j, w = 2*a-17;
        mpz_set_ui(m, j/4);
        for (int i = 0; i < w; ++i) {
            bits[i] = random_limb() & 1;
            mpz_mul_2exp(m, m, 1);
            mpz_add_ui(m, m, bits[i]);
        }
        /* Choose v so 9v+1 falls at this prefix, and rebuild the actual bits. */
        mpz_fdiv_q_ui(m, m, 9);
        mpz_mul_ui(m, m, 18);
        mpz_add_ui(m, m, 3);
        mpz_mul_2exp(m, m, a);
        mpz_setbit(m, a+w+8);
        mpz_add_ui(m, m, 1);
        mpz_fdiv_q_2exp(e, m, 1);
        int n = (int)mpz_size(m);
        write_words(mod, n, m);
        for (int i = 0; i < w; ++i) bits[i] = mpz_tstbit(e, a+w-1-i);
        for (int b = 3; b <= 6; b += 3) {
            mpz_set_ui(ref, b);
            mpz_powm(ref, ref, e, m);
            for (enum method method = ADDS; method < METHODS; ++method) {
                mpz_set_ui(value, b);
                int at = 0;
                for (int stage = 0; stage < 4; ++stage) {
                    do {
                        int width = 0, d = 0;
                        if (stage == 0) {
                            width = 7;
                            for (int i = 6; i >= 0; --i) d = 2*d+mpz_tstbit(e, a+w+i);
                        } else if (stage == 1) {
                            int start = at;
                            d = digit(&at, w, limit(b, method), method);
                            width = at-start;
                        } else {
                            width = stage == 2 ? 1 : a-1;
                            d = stage == 2;
                        }
                        for (int i = 0; i < width; ++i) {
                            mpz_mul(value, value, value);
                            mpz_mod(value, value, m);
                        }
                        if (d) {
                            limb scalar = 1;
                            for (int i = 0; i < d; ++i) scalar *= b;
                            write_words(input[0], n, value);
                            apply(input[0], n, b, scalar, stage == 0 ? GREEDY : method);
                            read_words(value, output, n);
                        }
                    } while (stage == 1 && at < w);
                }
                assert(mpz_cmp(value, ref) == 0);
                checks++;
            }
        }
    }
    printf("GMP powers %d\n", checks);
    mpz_clears(m, e, value, ref, NULL);
}

typedef struct { limb hash; int calls, corrections; } result;

static result run(int n, int base, enum method method, int verify) {
    int cap = limit(base, method);
    limb table[40] = {1};
    for (int i = 1; i <= cap; ++i) table[i] = table[i-1]*base;
    result r = {0, 0, 0};
    int at = 0;
    while (at < WIDTH) {
        int d = digit(&at, WIDTH, cap, method);
        if (!d) continue;
        const limb *x = input[at%POOL];
        r.corrections += apply(x, n, base, table[d], method);
        r.calls++;
        r.hash = 31*r.hash+output[0]+output[n-1];
        if (verify) compare(x, n, table[d]);
    }
    return r;
}

static void prepare(int n, int base, int forced) {
    for (int i = 0; i < POOL; ++i) {
        if (forced) {
            limb rem = mpn_divrem_1(input[i], 0, mod, n, base);
            assert(rem);
            if (base == 3) mpn_add_1(input[i], input[i], n, 1);
        } else {
            for (int j = 0; j < n; ++j) input[i][j] = random_limb();
            input[i][n-1] %= mod[n-1];
        }
    }
}

static void benchmark(int base, int forced) {
    const int sizes[] = {64, 512, 4096, 16384};
    uint64_t ns[2][METHODS] = {{0}};
    limb digest[METHODS] = {0};
    printf("base %d forced %d, times us per order\n", base, forced);
    for (int s = 0; s < 4; ++s) {
        int n = sizes[s];
        int repeats = 2097152/(n*WIDTH);
        if (!repeats) repeats = 1;
        for (int i = 0; i < n; ++i) mod[i] = random_limb();
        mod[n-1] = (1UL<<40) | (mod[n-1] & ((1UL<<36)-1));
        mod[0] |= 1;
        if (!mpn_mod_1(mod, n, 3)) mod[0] ^= 2;
        prepare(n, base, forced);
        result reference[METHODS];
        for (int j = 0; j < METHODS; ++j) {
            reference[j] = run(n, base, j, 1);
            if (forced && j != ADDS) assert(reference[j].calls == reference[j].corrections);
            digest[j] = 257*digest[j]+reference[j].hash;
        }
        assert(reference[ADDS].hash == reference[BINARY].hash);
        printf("%d x%d", n, repeats);
        for (int order = 0; order < 2; ++order) {
            for (int j = 0; j < METHODS; ++j) {
                int method = order ? METHODS-1-j : j;
                uint64_t start = cpu_ns();
                for (int t = 0; t < repeats; ++t) {
                    result r = run(n, base, method, 0);
                    assert(r.hash == reference[method].hash);
                    sink ^= r.hash;
                }
                uint64_t elapsed = cpu_ns()-start;
                ns[order][method] += elapsed;
                printf(" %" PRIu64, elapsed/1000);
            }
        }
        printf(" corrections");
        for (int j = 0; j < METHODS; ++j) printf(" %d", reference[j].corrections);
        printf("\n");
    }
    for (int j = 0; j < METHODS; ++j) {
        printf("%s %.3f %.3f %016lx\n", names[j], ns[0][j]/1e6, ns[1][j]/1e6, digest[j]);
    }
}

int main(void) {
    edges();
    powers();
    for (int i = 0; i < WIDTH; ++i) bits[i] = random_limb() >> 63;
    for (int b = 3; b <= 6; b += 3) {
        printf("base %d calls", b);
        for (int j = 0; j < METHODS; ++j) {
            int at = 0, count = 0;
            while (at < WIDTH) count += digit(&at, WIDTH, limit(b, j), j) != 0;
            printf(" %d", count);
        }
        printf("\n");
        for (int forced = 0; forced <= 1; ++forced) benchmark(b, forced);
    }
    return 0;
}
