/* Ordinary wheel sieving on ascending synthetic rows. The tiny complete
 * example and high public prime slices use the same update loop. */
#define main earlier_pilot
#include "prime_norm_window_sampler_pilot.c"
#undef main

enum { MAX_ROWS = 12288, MAX_WIDTH = 8192, BITS = 219000000 };
typedef __uint128_t wide;

typedef struct {
    uint64_t q, coefficient, remainder, jitter;
} Jump;

static Jump jumps[MAX_ROWS];
static uint64_t prefix[MAX_ROWS], scaled_q[MAX_ROWS];
static uint64_t origin[BATCH], wheel[BATCH];
static uint8_t blocked[MAX_ROWS][MAX_WIDTH/8];

static uint64_t pow2_mod(int bits, uint64_t p) {
    uint64_t a = 2, b = 1;
    for (; bits; bits /= 2) {
        if (bits & 1) b = (wide)a*b % p;
        a = (wide)a*a % p;
    }
    return b;
}

static void prepare(unsigned rows, unsigned bits, uint64_t top) {
    /* An interval for the total displacement in high-word units. */
    wide high = top;
    for (unsigned j = 1; j < rows; ++j) {
        uint64_t q, u, v;
        assert(scanf("%" SCNu64 " %" SCNu64 " %" SCNu64, &q, &u, &v) == 3);
        assert(q >= (UINT64_C(1)<<60) && q < (UINT64_C(1)<<61));
        assert(u < q && v < (UINT64_C(1)<<48) && bits >= 128);
        uint64_t before = high >> 64;
        high += ((wide)u<<64)/q;
        uint64_t after = high >> 64;
        assert(((high+1+2*j)>>64) == after);
        uint64_t remainder = (wide)pow2_mod(bits, q)*u % q;
        jumps[j] = (Jump){q, u+(2+before-after)*q, remainder, v};
    }
}

static inline uint64_t minus_mod(uint64_t a, uint64_t b, uint64_t p) {
    return a >= b ? a-b : a+p-b;
}

/* Subtractive Montgomery product x y / 2^64. Here x is any word, y < p,
 * p is a public sieve prime below 2^40, and inv is its positive inverse. */
static inline uint64_t mont(uint64_t x, uint64_t y, uint64_t p, uint64_t inv) {
    wide prod = (wide)x*y;
    uint64_t multiple = (uint64_t)prod*inv;
    return minus_mod(prod>>64, ((wide)multiple*p)>>64, p);
}

static inline unsigned visit(unsigned row, uint64_t pos, unsigned width) {
    if (pos >= width) return 0;
    uint8_t *byte = &blocked[row][pos/8];
    uint8_t bit = 1u << (pos%8);
    unsigned fresh = !(*byte & bit);
    *byte |= bit;
    return fresh;
}

static unsigned mark_rows(unsigned rows, unsigned width, unsigned bits,
                          uint64_t p, uint64_t start, uint64_t step) {
    assert(width < p && p < (UINT64_C(1)<<40) && step && step < p);
    uint64_t inv = 1;
    for (int k = 0; k < 6; ++k) inv *= 2-p*inv;
    uint64_t radix = ((wide)1<<64) % p;
    uint64_t square = (wide)radix*radix % p;
    uint64_t kmod = mont(pow2_mod(bits, p), square, p, inv);
    /* Prefix products give all public jump reciprocals with one inversion. */
    prefix[0] = radix;
    for (unsigned j = 1; j < rows; ++j) {
        scaled_q[j] = mont(jumps[j].q, square, p, inv);
        prefix[j] = mont(prefix[j-1], scaled_q[j], p, inv);
    }
    uint64_t back = mont(inverse(prefix[rows-1], p), square, p, inv);
    back = mont(back, square, p, inv);
    for (unsigned j = rows-1; j > 0; --j) {
        uint64_t current = mont(back, prefix[j-1], p, inv);
        back = mont(back, scaled_q[j], p, inv);
        prefix[j] = current;
    }
    assert(back == radix);
    uint64_t pos = (wide)(p-start)*inverse(step, p) % p;
    unsigned fresh = visit(0, pos, width);
    for (unsigned j = 1; j < rows; ++j) {
        Jump t = jumps[j];
        uint64_t numerator = minus_mod(mont(t.coefficient, kmod, p, inv), t.remainder%p, p);
        uint64_t delta = mont(numerator, prefix[j], p, inv);
        pos = minus_mod(minus_mod(pos, delta, p), t.jitter%p, p);
        fresh += visit(j, pos, width);
    }
    return fresh;
}

static void dump_mask(const char *label, uint64_t key, unsigned count,
                      unsigned rows, unsigned width) {
    printf("%s %" PRIu64 " %u ", label, key, count);
    for (unsigned j = 0; j < rows; ++j)
        for (unsigned i = 0; i < width/8; ++i)
            printf("%02x", blocked[j][i]);
    puts("");
}

static void tiny(void) {
    const unsigned rows = 16, width = 32;
    /* x0 = 2^127+37, n0 = 1 + m x0, m = primorial(31). */
    prepare(rows, 128, UINT64_C(1)<<63);
    unsigned start = 33;
    for (unsigned exponent = 8; exponent <= 20; exponent += 4) {
        unsigned count = 0;
        for (unsigned p = start; p < (1u<<exponent); p += 2) {
            if (small[p]) continue;
            uint64_t step = UINT64_C(200560490130) % p;
            uint64_t value = (1+(pow2_mod(127, p)+37)*step) % p;
            count += mark_rows(rows, width, 128, p, value, step);
        }
        dump_mask("mini", exponent, count, rows, width);
        start = (1u<<exponent)+1;
    }
    /* Check clipping beyond the 32-bit product range on the same toy rows.
     * The independent replay chooses the anchors and checks the whole mask. */
    uint64_t p, anchor;
    while (scanf("%" SCNu64 " %" SCNu64, &p, &anchor) == 2) {
        for (unsigned j = 0; j < rows; ++j)
            memset(blocked[j], 0, width/8);
        unsigned count = mark_rows(rows, width, 128, p, anchor, UINT64_C(200560490130)%p);
        dump_mask("slice", p, count, rows, width);
    }
}

static void top_slice(int bits) {
    uint64_t end = UINT64_C(1)<<bits, start = end-SPAN;
    memset(composite, 0, sizeof(composite));
    for (uint64_t p = 3; p*p < end; p += 2) {
        if (small[p]) continue;
        uint64_t j = (start+p-1)/p*p;
        if (j < p*p) j = p*p;
        if (!(j&1)) j += p;
        for (; j < end; j += 2*p) composite[j-start] = 1;
    }
    unsigned count = 0;
    for (int j = 1; j < SPAN && count < BATCH; j += 2)
        if (!composite[j]) primes[count++] = start+j;
    assert(count == BATCH);
}

static void reduce_input(const mpz_t value, uint64_t *out) {
    build(1, 0, BATCH);
    split(1, 0, BATCH, value);
    memcpy(out, residues, sizeof(residues));
    for (int i = 0; i < 3; ++i) {
        int k = (BATCH-1)*i/2;
        assert(out[k] == mpz_fdiv_ui(value, primes[k]));
    }
}

static void profile(int bits, unsigned rows, unsigned width, unsigned sample) {
    assert(rows <= MAX_ROWS && width <= MAX_WIDTH && sample && sample <= BATCH);
    double begin = seconds();
    prepare(rows, BITS, UINT64_C(1)<<63);
    gmp_randstate_t random;
    gmp_randinit_mt(random);
    gmp_randseed_ui(random, 20261220);
    mpz_t dummy, step;
    mpz_inits(dummy, step, NULL);
    /* A deliberately even dummy and an even step keep all data synthetic. */
    mpz_urandomb(dummy, random, 332192840);
    mpz_setbit(dummy, 332192839);
    mpz_clrbit(dummy, 0);
    mpz_primorial_ui(step, 1u<<20);
    mpz_divexact_ui(step, step, 6);
    mpz_mul_ui(step, step, 8);
    mpz_t power;
    mpz_init(power);
    mpz_ui_pow_ui(power, 3, 69863450);
    mpz_mul(step, step, power);
    mpz_clear(power);
    double init = seconds();
    top_slice(bits);
    double ready = seconds();
    reduce_input(dummy, origin);
    reduce_input(step, wheel);
    double reduced = seconds();
    printf("bits %d rows %u width %u powers %zu %zu public %lu %lu count %d\n",
           bits, rows, width, mpz_sizeinbase(dummy, 2), mpz_sizeinbase(step, 2),
           primes[0], primes[BATCH-1], BATCH);
    mpz_clears(dummy, step, NULL);
    gmp_randclear(random);
    unsigned count = 0;
    double started = seconds();
    for (unsigned k = 0; k < sample; ++k)
        count += mark_rows(rows, width, BITS, primes[k], origin[k], wheel[k]);
    double finish = seconds();
    unsigned check = 0;
    for (unsigned j = 0; j < rows; ++j)
        for (unsigned i = 0; i < width/8; ++i)
            check += __builtin_popcount(blocked[j][i]);
    assert(check == count);
    printf("init %.6f list %.6f trees %.6f apply %.6f verify %.6f sample %u new %u "
           "us_per_public %.6f ns_per_row %.6f\n",
           init-begin, ready-init, reduced-ready, finish-started, seconds()-finish, sample, count,
           1e6*((reduced-init)/BATCH+(finish-started)/sample),
           1e9*(finish-started)/sample/rows);
}

int main(int argc, char **argv) {
    assert(sizeof(unsigned long) == 8);
    for (unsigned p = 3; p*p < sizeof(small); p += 2)
        if (!small[p])
            for (unsigned j = p*p; j < sizeof(small); j += 2*p) small[j] = 1;
    if (argc == 1) tiny();
    else {
        assert(argc == 5);
        int bits = atoi(argv[1]);
        assert(24 <= bits && bits <= 40);
        profile(bits, atoi(argv[2]), atoi(argv[3]), atoi(argv[4]));
    }
    return 0;
}
