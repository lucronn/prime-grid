/* Score a full row by the high word of a dyadic linear phase.
 * Only synthetic words are timed. GMP supplies a separate small oracle. */
#include <assert.h>
#include <gmp.h>
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

enum { WIDTH = 32767, LIMBS = (332192840+63)/64, SEED = 219000000/64, ROWS = 300 };

typedef struct {
    __uint128_t low;
    uint64_t high;
} phase;

static phase add(phase x, phase y) {
    __uint128_t low = x.low+y.low;
    return (phase){low, x.high+y.high+(low < x.low)};
}

/* Keep limbs n-3 through n-1. The discarded positive carry is <2n
 * in units of the lowest retained limb, including partial products. */
static phase project(const uint64_t *a, const uint64_t *b, size_t n) {
    assert(n >= 4 && n <= LIMBS);
    __uint128_t low = 0, middle = 0;
    uint64_t high = 0;
    for (size_t j = 0; j < n; ++j) {
        size_t k = n-1-j;
        __uint128_t v = a[j];
        high += a[j]*b[k];
        if (k >= 1) {
            __uint128_t term = v*b[k-1];
            high += (uint64_t)(term >> 64);
            middle += (uint64_t)term;
        }
        if (k >= 2) {
            __uint128_t term = v*b[k-2];
            middle += term >> 64;
            low += (uint64_t)term;
        }
        if (k >= 3) low += (v*b[k-3]) >> 64;
    }
    middle += low >> 64;
    high += (uint64_t)(middle >> 64);
    return (phase){(middle << 64) | (uint64_t)low, high};
}

static int uncertain(phase x, uint64_t bound) {
    return x.low+bound < x.low;
}

static uint64_t state = 1729;

static uint64_t sample(void) {
    /* Reproducible dummy data for arithmetic and timing. */
    state ^= state << 13;
    state ^= state >> 7;
    state ^= state << 17;
    return state;
}

static void fill(uint64_t *a, size_t n) {
    for (size_t i = 0; i < n; ++i) a[i] = sample();
}

static void verify(void) {
    enum { MAX = 257 };
    uint64_t a[MAX], x[MAX], y[MAX];
    mpz_t multiplier, start, delta, actual;
    mpz_inits(multiplier, start, delta, actual, NULL);
    unsigned checks = 0, sharp = 0;
    for (int n = 4; n <= MAX; n += 11) {
        for (int test = 0; test < 6; ++test) {
            fill(a, n);
            fill(x, n);
            fill(y, n);
            if (test == 0) {
                for (int j = 0; j < n; ++j) a[j] = x[j] = y[j] = UINT64_MAX;
            }
            mpz_import(multiplier, n, -1, 8, 0, 0, a);
            mpz_import(start, n, -1, 8, 0, 0, x);
            mpz_import(delta, n, -1, 8, 0, 0, y);
            phase z = project(x, a, n);
            phase step = project(y, a, n);
            for (int i = 0; i < 127; ++i) {
                mpz_mul(actual, start, multiplier);
                mpz_fdiv_q_2exp(actual, actual, 64*(n-1));
                uint64_t expected = mpz_get_ui(actual);
                assert(expected == z.high || expected == z.high+1);
                if (expected != z.high) {
                    assert(uncertain(z, 2*n*(i+1)));
                    ++sharp;
                }
                ++checks;
                z = add(z, step);
                mpz_add(start, start, delta);
            }
        }
    }
    assert(sharp > 0);
    mpz_clears(multiplier, start, delta, actual, NULL);
    printf("GMP comparisons %u caught differences %u\n", checks, sharp);
}

static double seconds(void) {
    return (double)clock()/CLOCKS_PER_SEC;
}

static void pair_timings(void) {
    uint64_t *x = malloc(sizeof(*x)*LIMBS);
    uint64_t *y = malloc(sizeof(*y)*LIMBS);
    uint64_t *a = malloc(sizeof(*a)*LIMBS);
    uint64_t *words = malloc(sizeof(*words)*WIDTH);
    assert(x && y && a && words);
    double begin = seconds();
    fill(x, LIMBS);
    fill(y, LIMBS);
    printf("limbs %d input pair seconds %.6f\n", LIMBS, seconds()-begin);
    for (int rep = 0; rep < 5; ++rep) {
        double start = seconds();
        fill(a, LIMBS);
        phase offset = {((__uint128_t)sample() << 64), 0};
        offset.low |= sample();
        offset.high = sample();
        double generated = seconds();
        phase z = add(offset, project(x, a, LIMBS));
        phase step = project(y, a, LIMBS);
        double ready = seconds();
        unsigned guard = 0;
        for (uint64_t i = 0; i < WIDTH; ++i) {
            guard += uncertain(z, 2*LIMBS*(i+1));
            words[i] = z.high;
            z = add(z, step);
        }
        uint64_t total = 0;
        for (int i = 0; i < WIDTH; ++i) total += words[i];
        double end = seconds();
        printf("sample %d coefficient %.6f products %.6f replies %.6f total %.6f "
               "guard %u sum %" PRIu64 "\n", rep, generated-start, ready-generated,
               end-ready, end-start, guard, total);
    }
    free(x);
    free(y);
    free(a);
    free(words);
}

static phase times_small(phase x, uint64_t factor) {
    __uint128_t low = (__uint128_t)(uint64_t)x.low*factor;
    __uint128_t middle = (x.low >> 64)*factor+(low >> 64);
    return (phase){(middle << 64) | (uint64_t)low, x.high*factor+(uint64_t)(middle >> 64)};
}

/* Each cubic is evaluated at j and corrected for reduction modulo U.
 * The quotient is determined by the leading words except at a guard. */
static phase evaluate(const phase *products, const uint64_t *top, unsigned j,
                      phase period, uint64_t sum_powers) {
    __uint128_t numerator = 0;
    phase z = {0, 0};
    for (int k = 3; k >= 0; --k) {
        numerator = numerator*j+top[k];
        z = add(times_small(z, j), products[k]);
    }
    uint64_t wraps = numerator >> 64;
    assert(wraps == (numerator+sum_powers)/UINT64_MAX);
    phase correction = times_small(period, wraps);
    uint64_t borrow = z.low < correction.low;
    return (phase){z.low-correction.low, z.high-correction.high-borrow};
}

static void shared(size_t n, size_t seed, unsigned trials, int check) {
    assert(seed < n && seed >= 4);
    uint64_t *a = malloc(n*sizeof(*a));
    uint64_t *operand = calloc(n, sizeof(*operand));
    uint64_t *words = malloc(WIDTH*sizeof(*words));
    assert(a && operand && words);
    mpz_t exact[8], period, x, y, multiplier, direct;
    mpz_inits(period, x, y, multiplier, direct, NULL);
    for (int k = 0; k < 8; ++k) mpz_init(exact[k]);
    unsigned comparisons = 0;
    for (unsigned rep = 0; rep < trials; ++rep) {
        double begin = seconds();
        fill(a, n);
        phase offset = {(__uint128_t)sample() << 64, 0};
        offset.low |= sample();
        offset.high = sample();
        double made = seconds();
        /* Regenerate the same eight dummy inputs rather than storing 219 MB. */
        uint64_t saved = state;
        state = 98731;
        uint64_t top[8];
        phase products[8];
        double inputs = 0;
        for (int k = 0; k < 8; ++k) {
            double start = seconds();
            fill(operand, seed);
            top[k] = operand[seed-1];
            assert(top[k] != UINT64_MAX);
            inputs += seconds()-start;
            if (check) mpz_import(exact[k], seed, -1, 8, 0, 0, operand);
            products[k] = project(operand, a, n);
        }
        state = saved;
        memset(operand, 255, seed*sizeof(*operand));
        operand[0] -= 2;
        phase u = project(operand, a, n);
        if (check) {
            mpz_import(period, seed, -1, 8, 0, 0, operand);
            mpz_import(multiplier, n, -1, 8, 0, 0, a);
        }
        double ready = seconds();
        uint64_t total = 0;
        unsigned guards = 0;
        for (unsigned j = 0; j < ROWS; ++j) {
            uint64_t span = 1+j+j*j+j*j*j;
            phase start = evaluate(products, top, j, u, span);
            phase step = evaluate(products+4, top+4, j, u, span);
            phase z = add(start, offset);
            for (uint64_t i = 0; i < WIDTH; ++i) {
                uint64_t radius = 2*n*span*(i+1);
                guards += z.low < radius || uncertain(z, radius);
                words[i] = z.high;
                z = add(z, step);
            }
            for (int i = 0; i < WIDTH; ++i) total += words[i];
            if (check) {
                mpz_set_ui(x, 0);
                mpz_set_ui(y, 0);
                for (int k = 3; k >= 0; --k) {
                    mpz_mul_ui(x, x, j);
                    mpz_add(x, x, exact[k]);
                    mpz_mul_ui(y, y, j);
                    mpz_add(y, y, exact[k+4]);
                }
                mpz_mod(x, x, period);
                mpz_mod(y, y, period);
                for (unsigned r = 0; r <= 16; ++r) {
                    unsigned i = r*(WIDTH-1)/16;
                    mpz_mul_ui(direct, y, i);
                    mpz_add(direct, direct, x);
                    mpz_mul(direct, direct, multiplier);
                    mpz_fdiv_q_2exp(direct, direct, 64*(n-3));
                    phase exact_phase = {mpz_getlimbn(direct, 0), mpz_getlimbn(direct, 2)};
                    exact_phase.low |= (__uint128_t)mpz_getlimbn(direct, 1) << 64;
                    assert(words[i] == add(exact_phase, offset).high);
                    ++comparisons;
                }
            }
        }
        double stop = seconds();
        if (check) {
            assert(guards == 0);
        } else {
            printf("shared %u coefficient %.6f inputs %.6f products %.6f rows %.6f total %.6f "
                   "guards %u sum %" PRIu64 "\n", rep, made-begin, inputs, ready-made-inputs,
                   stop-ready, stop-begin, guards, total);
        }
    }
    if (check) printf("GMP cubic comparisons %u\n", comparisons);
    for (int k = 0; k < 8; ++k) mpz_clear(exact[k]);
    mpz_clears(period, x, y, multiplier, direct, NULL);
    free(words);
    free(operand);
    free(a);
}

int main(int argc, char **argv) {
    verify();
    if (argc == 1) {
        pair_timings();
    } else {
        assert(argc == 2 && strcmp(argv[1], "--shared") == 0);
        shared(13, 7, 2, 1);
        shared(LIMBS, SEED, 5, 0);
    }
    return 0;
}
