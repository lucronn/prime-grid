/* Synthetic three-row sieve pilot. The prime interval is public.
 * Reuse the cubic pilot's exact same scalar inverse and GMP reduction tree. */
#define main cubic_pilot_main
#include "prime_norm_window_sampler_pilot.c"
#undef main

enum { ROWS = 3, ROW_WIDTH = 7000000, MASK_BITS = 112242000 };
static uint64_t origin_residue[BATCH], step_residue[BATCH], wheel_residue[BATCH];
static uint64_t starts[BATCH][ROWS];
static uint64_t direct_origins[BATCH][ROWS];
static const uint64_t denominator[] = {4398046511329, 4398046612237};
static int64_t u[ROWS-1], v[ROWS-1];

static double reduce_operand(const mpz_t value, uint64_t *out) {
    double start = seconds();
    build(1, 0, BATCH);
    split(1, 0, BATCH, value);
    memcpy(out, residues, sizeof(residues));
    double duration = seconds()-start;
    for (int i = 0; i < 3; ++i) {
        int k = i*(BATCH-1)/2;
        assert(mpz_fdiv_ui(value, primes[k]) == out[k]);
    }
    return duration;
}

static uint64_t power_two(unsigned bits, uint64_t q) {
    uint64_t power = 2, result = 1;
    for (; bits; bits >>= 1) {
        if (bits & 1) result = (__uint128_t)result*power % q;
        power = (__uint128_t)power*power % q;
    }
    return result;
}

static void prepare(gmp_randstate_t random) {
    mpz_t operand, wheel, tmp;
    mpz_inits(operand, wheel, tmp, NULL);
    double start = seconds();
    mpz_set_ui(tmp, (UINT64_C(1) << 52)-SPAN);
    for (int i = 0; i < BATCH; ++i) {
        mpz_nextprime(tmp, tmp);
        primes[i] = mpz_get_ui(tmp);
        assert(primes[i] < (UINT64_C(1) << 52));
    }
    printf("public range %lu through %lu, generation %.6f CPU\n",
           primes[0], primes[BATCH-1], seconds()-start);

    /* Dummy first label, unrelated to the actual progression origin. */
    mpz_urandomb(operand, random, 332192840);
    mpz_setbit(operand, 332192839);
    double origin_time = reduce_operand(operand, origin_residue);
    mpz_urandomb(wheel, random, MASK_BITS);
    mpz_setbit(wheel, MASK_BITS-1);
    mpz_clrbit(wheel, 0);
    double wheel_time = reduce_operand(wheel, wheel_residue);

    /* y = K+K/2^40-1, x0=K-1. These fractions cross the upper end
     * on the first transition only. Maintain y mod q with short powers. */
    for (int j = 0; j < ROWS-1; ++j) {
        uint64_t q = denominator[j], a = q/(4-j), b = 823911+j;
        uint64_t ymod = (power_two(SEED_BITS, q)+power_two(SEED_BITS-40, q)-1) % q;
        u[j] = (int64_t)a-(j == 0 ? (int64_t)q : 0);
        v[j] = (int64_t)(q*b)-(int64_t)((__uint128_t)ymod*a % q);
    }
    mpz_mul_2exp(operand, wheel, SEED_BITS);
    mpz_mul_2exp(tmp, wheel, SEED_BITS-40);
    mpz_add(operand, operand, tmp);
    mpz_sub(operand, operand, wheel);
    mpz_clears(wheel, tmp, NULL);
    double step_time = reduce_operand(operand, step_residue);
    mpz_clear(operand);
    printf("batch %d origin %.6f wheel %.6f step %.6f total %.6f seconds\n",
           BATCH, origin_time, wheel_time, step_time, origin_time+wheel_time+step_time);
}

static uint64_t reduce_signed(__int128 value, uint64_t p) {
    int64_t r = value % (__int128)p;
    return r < 0 ? (uint64_t)(r+(int64_t)p) : (uint64_t)r;
}

static uint64_t multiply_mod(uint64_t x, uint64_t y, uint64_t p) {
    return (__uint128_t)x*y % p;
}

static uint64_t shared_batch(void) {
    uint64_t checksum = 0;
    for (int i = 0; i < BATCH; ++i) {
        uint64_t p = primes[i], step = step_residue[i];
        /* The general replay handles singular moduli separately. */
        assert(denominator[0] % p && denominator[1] % p && step);
        uint64_t q = multiply_mod(denominator[0], denominator[1], p);
        uint64_t inv = inverse(multiply_mod(step, q, p), p);
        uint64_t first = multiply_mod(origin_residue[i], q, p);
        uint64_t root = multiply_mod(p-first, inv, p);
        starts[i][0] = root;
        checksum ^= root;
        for (int j = 0; j < ROWS-1; ++j) {
            __int128 delta = (__int128)u[j]*step+(__int128)v[j]*wheel_residue[i];
            uint64_t h = multiply_mod(reduce_signed(delta, p), denominator[1-j], p);
            uint64_t change = multiply_mod(h, inv, p);
            root = root >= change ? root-change : root+p-change;
            starts[i][j+1] = root;
            checksum ^= root;
        }
    }
    return checksum;
}

static void prepare_comparison(void) {
    for (int i = 0; i < BATCH; ++i) {
        uint64_t p = primes[i], step = step_residue[i];
        direct_origins[i][0] = origin_residue[i];
        for (int j = 0; j < ROWS-1; ++j) {
            __int128 delta = (__int128)u[j]*step+(__int128)v[j]*wheel_residue[i];
            uint64_t shift = multiply_mod(reduce_signed(delta, p),
                                          inverse(denominator[j] % p, p), p);
            direct_origins[i][j+1] = (direct_origins[i][j]+shift) % p;
        }
    }
}

static uint64_t direct_batch(void) {
    /* Give the control every reduced starting value together with the
     * common step. It can share its inverse without any rational updates. */
    uint64_t checksum = 0;
    for (int i = 0; i < BATCH; ++i) {
        uint64_t p = primes[i], inv = inverse(step_residue[i], p);
        for (int j = 0; j < ROWS; ++j) {
            uint64_t root = multiply_mod(p-direct_origins[i][j], inv, p);
            checksum ^= root;
            starts[i][j] = root;
        }
    }
    return checksum;
}

static unsigned validate(void) {
    unsigned hits = 0;
    for (int i = 0; i < BATCH; ++i) {
        uint64_t p = primes[i], step = step_residue[i];
        for (int j = 0; j < ROWS; ++j) {
            uint64_t root = starts[i][j];
            assert(root < p && (multiply_mod(root, step, p)+direct_origins[i][j]) % p == 0);
            hits += root < ROW_WIDTH;
        }
    }
    printf("verified %d congruences, %u clipped hits\n", ROWS*BATCH, hits);
    return hits;
}

static void low_window(void) {
    for (unsigned p = 3; p*p < 65536; p += 2)
        if (!small[p])
            for (unsigned j = p*p; j < 65536; j += 2*p) small[j] = 1;
    fill_batch((UINT64_C(1) << 32)-SPAN);
    uint32_t state = 30007;
    for (int i = 0; i < BATCH; ++i) {
        uint64_t p = primes[i];
        origin_residue[i] = sample_word(&state) % p;
        wheel_residue[i] = 1+sample_word(&state) % (p-1);
        step_residue[i] = 1+sample_word(&state) % (p-1);
    }
    prepare_comparison();
    uint64_t direct = direct_batch();
    assert(shared_batch() == direct);
    assert(validate() > 0);
}

int main(void) {
    assert(sizeof(unsigned long) >= 8);
    gmp_randstate_t random;
    gmp_randinit_mt(random);
    gmp_randseed_ui(random, 205208);
    prepare(random);
    gmp_randclear(random);
    prepare_comparison();
    for (int trial = 0; trial < 5; ++trial) {
        double begin = seconds();
        uint64_t direct = direct_batch();
        double middle = seconds();
        double direct_time = 1e9*(middle-begin)/BATCH;
        if (trial == 0) validate();
        begin = seconds();
        uint64_t checksum = shared_batch();
        double time_per_prime = 1e9*(seconds()-begin)/BATCH;
        assert(direct == checksum);
        printf("ns per prime: full starts %.5f, shifts %.5f, checksum %" PRIu64 "\n",
               direct_time, time_per_prime, checksum);
    }
    validate();
    low_window();
    return 0;
}
