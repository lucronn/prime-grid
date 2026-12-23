// Generate z and s^(2^h) z modulo 1+k*2^m, with one wide-by-short product.
#include <gmp.h>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <sys/resource.h>

static_assert(GMP_NUMB_BITS == 64);

static void require(bool condition) {
    if (!condition) {
        std::fputs("Proth pair check failed\n", stderr);
        std::exit(1);
    }
}

static double seconds(clockid_t id) {
    timespec stamp{};
    require(clock_gettime(id, &stamp) == 0);
    return stamp.tv_sec + stamp.tv_nsec * 1e-9;
}

static void draw_bits(mpz_t output, unsigned bits) {
    const unsigned limbs = (bits + 63) / 64;
    auto data = mpz_limbs_write(output, limbs);
    arc4random_buf(data, limbs * sizeof(*data));
    if (bits % 64) data[limbs - 1] >>= 64 - bits % 64;
    mpz_limbs_finish(output, limbs);
}

// Sample from [0,k] x [0,2^m), accepting only the prefix through k*2^m.
static void sample(mpz_t z, mpz_t scratch, const mpz_t k, unsigned m) {
    do {
        do {
            draw_bits(scratch, mpz_sizeinbase(k, 2));
        } while (mpz_cmp(scratch, k) > 0);
        draw_bits(z, m);
    } while (mpz_cmp(scratch, k) == 0 && mpz_sgn(z) != 0);
    mpz_mul_2exp(scratch, scratch, m);
    mpz_add(z, z, scratch);
}

// For x = lo + (q*k + r) * 2^m, return lo + r * 2^m - q, reduced into [0,n).
static void reduce(mpz_t y, mpz_t quotient, mpz_t scratch, const mpz_t x,
                   const mpz_t k, unsigned m, const mpz_t n) {
    mpz_tdiv_q_2exp(scratch, x, m);
    mpz_tdiv_qr(quotient, scratch, scratch, k);
    mpz_tdiv_r_2exp(y, x, m);
    mpz_mul_2exp(scratch, scratch, m);
    mpz_add(y, y, scratch);
    mpz_sub(y, y, quotient);
    if (mpz_sgn(y) < 0) {
        mpz_add(y, y, n);
        mpz_sub_ui(quotient, quotient, 1);
    }
}

static void verify(const mpz_t y, const mpz_t quotient, mpz_t scratch, const mpz_t x,
                   const mpz_t k, unsigned m, const mpz_t n) {
    require(mpz_sgn(y) >= 0 && mpz_cmp(y, n) < 0);
    mpz_mul(scratch, quotient, k);
    mpz_mul_2exp(scratch, scratch, m);
    mpz_add(scratch, scratch, quotient);
    mpz_add(scratch, scratch, y);
    require(mpz_cmp(scratch, x) == 0);
}

static void controls(const mpz_t k, const mpz_t s, unsigned h) {
    constexpr unsigned m = 32768;
    mpz_t n, factor, z, x, y, q, scratch, reference;
    mpz_inits(n, factor, z, x, y, q, scratch, reference, nullptr);
    mpz_mul_2exp(n, k, m);
    mpz_add_ui(n, n, 1);
    mpz_pow_ui(factor, s, 1UL << h);
    mpz_sub_ui(x, n, 1);
    reduce(y, q, scratch, x, k, m, n);
    require(mpz_cmp(y, x) == 0 && mpz_sgn(q) == 0);
    for (int test = 0; test < 5; ++test) {
        if (test < 2) mpz_set_ui(z, test);
        if (test == 2) mpz_sub_ui(z, n, 1);
        if (test >= 3) sample(z, scratch, k, m);
        mpz_mul(x, z, factor);
        reduce(y, q, scratch, x, k, m, n);
        verify(y, q, scratch, x, k, m, n);
        mpz_set(reference, s);
        for (unsigned j = 0; j < h; ++j) {
            mpz_mul(reference, reference, reference);
            mpz_mod(reference, reference, n);
        }
        mpz_mul(reference, reference, z);
        mpz_mod(reference, reference, n);
        require(mpz_cmp(reference, y) == 0);
    }
    mpz_clears(n, factor, z, x, y, q, scratch, reference, nullptr);
}

int main(int argc, char** argv) {
    const bool chain = argc > 3 && std::strcmp(argv[3], "--chain") == 0;
    require(argc == (chain ? 22 : 7));
    const unsigned m = std::strtoul(argv[1], nullptr, 10);
    require(m == 32768 || m == 332192752);
    mpz_t k, n, s, factor, z, x, y, q, scratch;
    mpz_inits(k, n, s, factor, z, x, y, q, scratch, nullptr);
    require(mpz_set_str(k, argv[2], 10) == 0 && mpz_sgn(k) > 0 && mpz_sizeinbase(k, 2) <= 86);
    mpz_mul_2exp(n, k, m);
    mpz_add_ui(n, n, 1);
    const unsigned depths[] = {1, 3, 5, 7};
    const unsigned lengths[] = {12, 4, 0, 2};
    int arg = chain ? 4 : 3;
    for (unsigned i = 0; i < 4; ++i) {
        const unsigned h = depths[i];
        const unsigned count = chain ? lengths[i] : 1;
        if (!count) continue;
        require(mpz_set_str(s, argv[arg], 10) == 0 && mpz_sgn(s) > 0 && mpz_sizeinbase(s, 2) <= 128);
        controls(k, s, h);
        const double wall = seconds(CLOCK_MONOTONIC);
        const double start = seconds(CLOCK_PROCESS_CPUTIME_ID);
        do {
            sample(z, scratch, k, m);
        } while (chain && mpz_sgn(z) == 0);
        const double draw_cpu = seconds(CLOCK_PROCESS_CPUTIME_ID) - start;
        const double draw_wall = seconds(CLOCK_MONOTONIC) - wall;
        require(mpz_sgn(z) >= 0 && mpz_cmp(z, n) < 0);
        double step_cpu = 0, step_wall = 0;
        for (unsigned j = 0; j < count; ++j) {
            require(mpz_set_str(s, argv[arg++], 10) == 0 && mpz_sgn(s) > 0 && mpz_sizeinbase(s, 2) <= 128);
            const double before = seconds(CLOCK_MONOTONIC);
            const double cpu = seconds(CLOCK_PROCESS_CPUTIME_ID);
            mpz_pow_ui(factor, s, 1UL << h);
            mpz_mul(x, z, factor);
            reduce(y, q, scratch, x, k, m, n);
            mpz_swap(z, y);
            step_cpu += seconds(CLOCK_PROCESS_CPUTIME_ID) - cpu;
            step_wall += seconds(CLOCK_MONOTONIC) - before;
            verify(z, q, scratch, x, k, m, n);
        }
        rusage usage{};
        require(getrusage(RUSAGE_SELF, &usage) == 0);
        std::printf("%u %u %zu %.9f %.9f %.9f %.9f %ld\n", h, count, mpz_sizeinbase(factor, 2),
                    draw_cpu, draw_wall, step_cpu / count, step_wall / count, usage.ru_maxrss);
        std::fflush(stdout);
    }
    require(arg == argc);
    mpz_clears(k, n, s, factor, z, x, y, q, scratch, nullptr);
}
