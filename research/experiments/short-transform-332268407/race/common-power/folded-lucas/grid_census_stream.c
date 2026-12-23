/* Compute the batch symbol by reciprocity, keeping powers modulo the odd trace. */
#include <gmp.h>
#include <stdint.h>
#include <stddef.h>

/* The caller supplies increasing prime exponents, the odd trace part d in
   hexadecimal, and (optionally) space for one signed byte per exponent. */
int sweep(const uint32_t *labels, size_t count, const char *odd_hex,
          int8_t *symbols, char *residue_hex) {
    mpz_t d, z, step, v, product;
    mpz_inits(d, z, step, v, product, NULL);
    int result = 2;
    if (mpz_set_str(d, odd_hex, 16) || mpz_sgn(d) <= 0 || mpz_even_p(d))
        goto done;
    const int flip = mpz_tstbit(d, 1) ? -1 : 1;
    mpz_set_ui(z, 1);
    mpz_set_ui(product, 1);
    uint32_t previous = 0;
    for (size_t i = 0; i < count; ++i) {
        if (labels[i] <= previous)
            goto done;
        uint32_t gap = labels[i] - previous;
        previous = labels[i];
        if (gap <= 128) {
            mpz_mul_2exp(z, z, gap);
        } else {
            mpz_set_ui(step, 2);
            mpz_powm_ui(step, step, gap, d);
            mpz_mul(z, z, step);
        }
        mpz_mod(z, z, d);
        mpz_sub_ui(v, z, 1);
        if (symbols)
            symbols[i] = (int8_t)(flip * mpz_jacobi(v, d));
        mpz_mul(product, product, v);
        mpz_mod(product, product, d);
    }
    mpz_get_str(residue_hex, 16, product);
    result = mpz_jacobi(product, d);
    if (count % 2)
        result *= flip;
done:
    mpz_clears(d, z, step, v, product, NULL);
    return result;
}
