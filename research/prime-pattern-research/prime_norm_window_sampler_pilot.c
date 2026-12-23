/* Cost of the first ordinary sieve stage on dummy data. Use the existing
 * GMP tree, with every prime in a window instead of the earlier class filter. */
#pragma push_macro("main")
#undef main
#define main cmbatch_reference
#include "quadratic_line_radius_strip_singular_grid_cmbatch.c"
#pragma pop_macro("main")

#include <inttypes.h>

enum { WIDTH = 32767, BLOCKS = 300, SAMPLE = 2048, MAX_ORDER = 14 };
static uint64_t occupied[BLOCKS][512];

static double seconds(void) {
    return (double)clock() / CLOCKS_PER_SEC;
}

static void fill_batch(uint64_t low) {
    uint64_t high = low + SPAN;
    assert((low & 1) == 0 && high <= (UINT64_C(1) << 32));
    memset(composite, 0, SPAN);
    for (uint64_t p = 3; p*p < high; p += 2) {
        if (small[p]) continue;
        uint64_t multiple = (low+p-1)/p*p;
        if (multiple < p*p) multiple = p*p;
        if (!(multiple & 1)) multiple += p;
        for (uint64_t j = multiple; j < high; j += 2*p)
            composite[j-low] = 1;
    }
    size_t count = 0;
    for (int j = 1; j < SPAN && count < BATCH; j += 2)
        if (!composite[j]) primes[count++] = low+j;
    assert(count == BATCH);
}

static void sample_reduction(gmp_randstate_t random, int bits) {
    /* An artificial input with the physical storage width. No candidate. */
    mpz_t value;
    mpz_init(value);
    double start = seconds();
    mpz_urandomb(value, random, bits);
    mpz_setbit(value, bits-1);
    double generated = seconds();
    build(1, 0, BATCH);
    double built = seconds();
    split(1, 0, BATCH, value);
    double reduced = seconds();
    for (size_t i = 0; i <= 4; ++i) {
        size_t j = (BATCH-1)*i/4;
        assert(residues[j] == mpz_fdiv_ui(value, primes[j]));
    }
    printf("input %d generate %.6f tree %.6f reduce %.6f combined_us %.5f\n",
           bits, generated-start, built-generated, reduced-built,
           1e6*(reduced-generated)/BATCH);
    mpz_clear(value);
}

static uint64_t inverse(uint64_t x, uint64_t p) {
    int64_t a = 0, b = 1;
    uint64_t r = p;
    while (x) {
        uint64_t quotient = r/x;
        uint64_t next = r-quotient*x;
        int64_t coefficient = a-(int64_t)quotient*b;
        r = x;
        x = next;
        a = b;
        b = coefficient;
    }
    assert(r == 1);
    return a < 0 ? (uint64_t)(a+(int64_t)p) : (uint64_t)a;
}

static uint64_t evaluate(const uint64_t *row, int order, unsigned j,
                         uint64_t correction, uint64_t u, uint64_t p) {
    uint64_t acc = row[order-1];
    for (int k = order-2; k >= 0; --k)
        acc = (acc*j+row[k]) % p;
    return (acc+p-(correction*u % p)) % p;
}

static void strike(unsigned j, uint64_t origin, uint64_t step, uint64_t p) {
    if (step == 0) {
        if (origin == 0) {
            memset(occupied[j], 255, sizeof(occupied[j]));
            occupied[j][0] &= ~UINT64_C(1);
        }
        return;
    }
    uint64_t first = (p-origin)*inverse(step, p) % p;
    if (first < WIDTH) {
        uint64_t slot = first+1;
        occupied[j][slot >> 6] |= UINT64_C(1) << (slot & 63);
    }
}

static uint32_t sample_word(uint32_t *state) {
    *state = *state * UINT32_C(1664525) + UINT32_C(1013904223);
    return *state;
}

static void deep_sweep(void) {
    /* Price the root operation alone for a second-stage window. Supply
     * the reduced line data and prime list for free. */
    mpz_t candidate;
    mpz_init_set_ui(candidate, (UINT64_C(1) << 52)-SPAN);
    for (size_t i = 0; i < SAMPLE; ++i) {
        mpz_nextprime(candidate, candidate);
        primes[i] = mpz_get_ui(candidate);
        assert(primes[i] < (UINT64_C(1) << 52));
    }
    mpz_clear(candidate);
    uint64_t origin[BLOCKS], step[BLOCKS];
    uint32_t state = 503;
    for (unsigned j = 0; j < BLOCKS; ++j) {
        uint64_t a = sample_word(&state);
        uint64_t b = sample_word(&state);
        origin[j] = ((a << 20) + (sample_word(&state) >> 12)) % primes[0];
        step[j] = 1+((b << 20) + (sample_word(&state) >> 12)) % (primes[0]-1);
    }
    for (unsigned pass = 0; pass < 3; ++pass) {
        uint64_t checksum = 0;
        double start = seconds();
        for (size_t i = 0; i < SAMPLE; ++i) {
            uint64_t p = primes[i];
            for (unsigned j = 0; j < BLOCKS; ++j) {
                __uint128_t product = (__uint128_t)(p-origin[j])*inverse(step[j], p);
                checksum ^= (uint64_t)(product % p);
            }
        }
        double duration = seconds()-start;
        printf("52-bit roots %d checksum %" PRIu64 " us_per_prime_all_lines %.5f\n",
               SAMPLE*BLOCKS, checksum, duration*1e6/SAMPLE);
        assert(checksum != 0);
        for (size_t i = 0; i < SAMPLE; i += 17) {
            uint64_t p = primes[i], slope = step[i % BLOCKS];
            assert((__uint128_t)slope*inverse(slope, p) % p == 1);
        }
    }
}

static void sweep(int order, int spacing) {
    /* Independently check the generator on coherent small lines in Python.
     * Here synthetic word residues exercise the full per-prime workload. */
    uint32_t state = 17531;
    uint64_t wraps[BLOCKS][2];
    for (unsigned j = 0; j < BLOCKS; ++j)
        for (int side = 0; side < 2; ++side)
            wraps[j][side] = sample_word(&state);
    memset(occupied, 255, sizeof(occupied));
    for (unsigned j = 0; j < BLOCKS; ++j)
        for (unsigned slot = 1; slot <= WIDTH; slot += spacing)
            occupied[j][slot >> 6] &= ~(UINT64_C(1) << (slot & 63));

    double start = seconds();
    for (int i = 0; i < SAMPLE; ++i) {
        uint64_t p = primes[i];
        uint64_t coef[2][MAX_ORDER];
        for (int side = 0; side < 2; ++side)
            for (int k = 0; k < order; ++k)
                coef[side][k] = sample_word(&state) % p;
        uint64_t u = sample_word(&state) % p;
        uint64_t origin = sample_word(&state) % p;
        uint64_t step = 1+sample_word(&state) % (p-1);
        for (unsigned j = 0; j < BLOCKS; ++j) {
            uint64_t x = evaluate(coef[0], order, j, wraps[j][0], u, p);
            uint64_t y = evaluate(coef[1], order, j, wraps[j][1], u, p);
            strike(j, (origin+step*x) % p, step*y % p, p);
        }
    }
    unsigned left = 0;
    for (unsigned j = 0; j < BLOCKS; ++j)
        for (int k = 0; k < 512; ++k)
            left += __builtin_popcountll(~occupied[j][k]);
    double elapsed = seconds()-start;
    printf("sweep %d spacing %d us_per_prime_all_lines %.5f left %u\n",
           order, spacing, elapsed*1e6/SAMPLE, left);
}

static void verify(void) {
    /* A direct check of every position and the constant-slope edge cases. */
    const uint64_t p = 1048583;
    const uint64_t row[] = {57, 13, 231, 521};
    for (unsigned j = 0; j < 12; ++j) {
        uint64_t x = evaluate(row, 4, j, 5, 7, p);
        assert(x == (22+13*j+231*j*j+521*j*j*j) % p);
        uint64_t step = j < 2 ? 0 : inverse(x+1, p);
        uint64_t origin = j < 2 ? j : (p-(j*1021)*step % p) % p;
        strike(j, origin, step, p);
        for (int i = 0; i < WIDTH; ++i) {
            uint64_t flag = occupied[j][(i+1) >> 6] >> ((i+1) & 63);
            assert((flag & 1) == ((origin+step*i) % p == 0));
        }
    }
}

enum { SEED_BITS = 219000000, ORDER = 4, INPUTS = 2*ORDER+2 };
static uint32_t reduced[INPUTS][BATCH];

static uint64_t start_modulus(uint64_t p) {
    uint64_t power = 2, value = 1;
    for (unsigned n = SEED_BITS; n; n >>= 1) {
        if (n & 1) value = value*power % p;
        power = power*power % p;
    }
    return (value+p-3) % p;
}

static void coherent(gmp_randstate_t random) {
    /* Measure all operations on a single coherent dummy batch. The two
     * fixed inputs have the bit widths of the offset and step only. */
    uint64_t top[2][ORDER], wraps[BLOCKS][2];
    double start = seconds(), control = 0;
    fill_batch((UINT64_C(1) << 32)-SPAN);
    for (int k = 0; k < INPUTS; ++k) {
        int bits = SEED_BITS;
        if (k == 2*ORDER) bits = 332192840;
        if (k == 2*ORDER+1) bits = 112242000;
        mpz_t value, high;
        mpz_inits(value, high, NULL);
        mpz_urandomb(value, random, bits);
        if (k < 2*ORDER) {
            mpz_fdiv_q_2exp(high, value, SEED_BITS-64);
            top[k/ORDER][k%ORDER] = mpz_get_ui(high);
            assert(mpz_get_ui(high) != UINT64_MAX);
        } else {
            mpz_setbit(value, bits-1);
        }
        build(1, 0, BATCH);
        split(1, 0, BATCH, value);
        for (size_t i = 0; i < BATCH; ++i) reduced[k][i] = (uint32_t)residues[i];
        double check_start = seconds();
        for (size_t i = 0; i < 3; ++i) {
            size_t index = i*(BATCH-1)/2;
            assert(reduced[k][index] == mpz_fdiv_ui(value, primes[index]));
        }
        control += seconds()-check_start;
        mpz_clears(value, high, NULL);
    }
    for (unsigned j = 0; j < BLOCKS; ++j) {
        for (int side = 0; side < 2; ++side) {
            __uint128_t numerator = 0, uncertainty = 0;
            for (int k = ORDER-1; k >= 0; --k) {
                numerator = numerator*j+top[side][k];
                uncertainty = uncertainty*j+1;
            }
            wraps[j][side] = (uint64_t)(numerator >> 64);
            assert(wraps[j][side] == (numerator+uncertainty)/UINT64_MAX);
        }
    }
    double made = seconds();
    memset(occupied, 0, sizeof(occupied));
    for (int i = 0; i < BATCH; ++i) {
        uint64_t p = primes[i], u = start_modulus(p);
        uint64_t coef[2][ORDER];
        for (int side = 0; side < 2; ++side)
            for (int k = 0; k < ORDER; ++k)
                coef[side][k] = reduced[side*ORDER+k][i];
        uint64_t origin = reduced[2*ORDER][i], step = reduced[2*ORDER+1][i];
        for (unsigned j = 0; j < BLOCKS; ++j) {
            uint64_t x = evaluate(coef[0], ORDER, j, wraps[j][0], u, p);
            uint64_t y = evaluate(coef[1], ORDER, j, wraps[j][1], u, p);
            strike(j, (origin+step*x) % p, step*y % p, p);
        }
    }
    unsigned changed = 0;
    for (unsigned j = 0; j < BLOCKS; ++j)
        for (int k = 0; k < 512; ++k)
            changed += __builtin_popcountll(occupied[j][k]);
    double finish = seconds();
    printf("coherent generate_and_reduce %.6f apply %.6f verify %.6f total_cpu %.6f changed %u\n",
           made-start-control, finish-made, control, finish-start-control, changed);
}

int main(int argc, char **argv) {
    verify();
    for (unsigned p = 3; p*p < 65536; p += 2)
        if (!small[p])
            for (unsigned j = p*p; j < 65536; j += 2*p) small[j] = 1;
    gmp_randstate_t random;
    gmp_randinit_mt(random);
    gmp_randseed_ui(random, 5011);
    printf("GMP %s primes %d sweep primes %d\n", gmp_version, BATCH, SAMPLE);
    if (argc == 2 && !strcmp(argv[1], "--deep")) {
        deep_sweep();
        gmp_randclear(random);
        return 0;
    }
    if (argc == 2 && !strcmp(argv[1], "--coherent")) {
        coherent(random);
        gmp_randclear(random);
        return 0;
    }
    if (argc != 1) return 2;
    for (int i = 0; i < 2; ++i) {
        uint64_t low = i ? (UINT64_C(1) << 32)-SPAN : (UINT64_C(1) << 20);
        double start = seconds();
        fill_batch(low);
        printf("batch %lu %lu setup_us %.6f\n", primes[0], primes[BATCH-1],
               (seconds()-start)*1e6/BATCH);
        for (int order = 4; order <= 10; order += 6) {
            sweep(order, 1);
            sweep(order, 16);
        }
        sample_reduction(random, 219000000);
    }
    gmp_randclear(random);
    return 0;
}
