// Compute just the free group exponent bits of a sparse square by a rational sum.
#include <assert.h>
#include <gmp.h>
#include <stdio.h>
#include <time.h>

enum { WIDTH = 1180672, BITS = WIDTH + 8 };

// Return the numerator over 9^(b-a-1) times the odd product for the segment
// sum of (4/9)^(j-a)/(2j+1). Store also 9^(b-a), always modulo 2^BITS.
static void series(int a, int b, mpz_t num, mpz_t odd, mpz_t nine) {
    if (b-a <= 16) {
        mpz_set_ui(num, 1);
        mpz_set_ui(odd, 2*a+1);
        mpz_set_ui(nine, 9);
        for (int j = a+1; j < b; ++j) {
            mpz_mul_ui(num, num, 9*(2*j+1));
            mpz_addmul_ui(num, odd, 1UL << (2*(j-a)));
            mpz_mul_ui(odd, odd, 2*j+1);
            mpz_mul_ui(nine, nine, 9);
        }
        return;
    }
    int mid = (a+b)/2;
    mpz_t right, right_odd, right_nine;
    mpz_inits(right, right_odd, right_nine, NULL);
    series(a, mid, num, odd, nine);
    series(mid, b, right, right_odd, right_nine);
    mpz_mul(num, num, right_odd);
    mpz_mul(num, num, right_nine);
    mpz_mul(right, right, odd);
    mpz_mul_2exp(right, right, 2*(mid-a));
    mpz_add(num, num, right);
    mpz_mul(odd, odd, right_odd);
    mpz_mul(nine, nine, right_nine);
    mpz_fdiv_r_2exp(num, num, BITS);
    mpz_fdiv_r_2exp(odd, odd, BITS);
    mpz_fdiv_r_2exp(nine, nine, BITS);
    mpz_clears(right, right_odd, right_nine, NULL);
}

static void check_low(const mpz_t coefficient) {
    mpz_t value;
    mpz_init(value);
    for (int bits = 4; bits <= 512; bits *= 2) {
        mpz_set_ui(value, 5);
        for (int i = 0; i < bits; ++i) {
            mpz_mul(value, value, value);
            mpz_fdiv_r_2exp(value, value, 2*bits+2);
        }
        mpz_sub_ui(value, value, 1);
        mpz_fdiv_q_2exp(value, value, bits+2);
        mpz_mul(value, value, coefficient);
        mpz_fdiv_r_2exp(value, value, bits);
        assert(mpz_cmp_ui(value, 1) == 0);
    }
    mpz_clear(value);
}

int main(void) {
    mpz_t num, odd, nine, modulus, coefficient, offset, converted, check;
    mpz_inits(num, odd, nine, modulus, coefficient, offset, converted, check, NULL);
    mpz_setbit(modulus, BITS);
    clock_t start = clock();
    series(0, BITS/2, num, odd, nine);
    // log(5)/4 = sum (4/9)^j / (3(2j+1)) = 3*num/(nine*odd).
    mpz_mul_ui(num, num, 3);
    int invertible = mpz_invert(coefficient, num, modulus);
    assert(invertible);
    mpz_mul(coefficient, coefficient, nine);
    mpz_mul(coefficient, coefficient, odd);
    mpz_fdiv_r_2exp(coefficient, coefficient, BITS);
    double setup = (double)(clock()-start)/CLOCKS_PER_SEC;
    check_low(coefficient);
    mpz_mul(odd, odd, nine);
    gmp_randstate_t rng;
    gmp_randinit_default(rng);
    gmp_randseed_ui(rng, 20261219);
    clock_t elapsed = 0;
    for (int j = 0; j < 26; ++j) {
        mpz_urandomb(offset, rng, WIDTH-75);
        mpz_mul_ui(offset, offset, 90);
        mpz_add_ui(offset, offset, 27);
        start = clock();
        mpz_mul(converted, coefficient, offset);
        mpz_fdiv_r_2exp(converted, converted, BITS);
        elapsed += clock()-start;
        mpz_mul(check, converted, num);
        mpz_submul(check, odd, offset);
        assert(mpz_divisible_2exp_p(check, BITS));
    }
    printf("Bits %d, checks 8+26, low 32 bits %08lx, setup %.6f s, 26 products %.6f s\n",
           BITS, mpz_get_ui(coefficient) & 0xffffffffUL, setup, (double)elapsed/CLOCKS_PER_SEC);
    gmp_randclear(rng);
    mpz_clears(num, odd, nine, modulus, coefficient, offset, converted, check, NULL);
    return 0;
}
