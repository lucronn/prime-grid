/* Validate a complete shift-zero Mlucas 21.0.2 P-1 checkpoint and its GCD. */
#include <gmp.h>
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static uint64_t
little(const unsigned char *bytes, size_t length)
{
    uint64_t value = 0;
    while (length > 0)
        value = (value << 8) | bytes[--length];
    return value;
}

static int
fail(const char *message)
{
    fprintf(stderr, "%s\n", message);
    return 1;
}

int
main(int argc, char **argv)
{
    int stage_two = argc == 6 && strcmp(argv[5], "stage2") == 0;
    if (argc != 5 && !stage_two)
        return fail("usage: checkpoint-gcd p encoded-iteration fft-words file [stage2]");
    unsigned long p = strtoul(argv[1], NULL, 10);
    uint64_t steps = strtoull(argv[2], NULL, 10);
    unsigned long fft = strtoul(argv[3], NULL, 10);
    if (p < 3 || p > UINT32_MAX || !steps || !fft || fft % 1024)
        return fail("unsupported checkpoint parameters");
    size_t count = (p + 7) / 8;
    unsigned char header[10], trailer[37];
    unsigned char *data = malloc(count);
    FILE *file = fopen(argv[4], "rb");
    if (!file || !data || fread(header, 1, sizeof(header), file) != sizeof(header) ||
        fread(data, 1, count, file) != count ||
        fread(trailer, 1, sizeof(trailer), file) != sizeof(trailer) || fgetc(file) != EOF)
        return fail("unexpected checkpoint size or read error");
    fclose(file);
    if (header[0] != 3 || header[1] != 1 || little(header + 2, 8) != steps ||
        little(trailer + 18, 3) != fft / 1024 ||
        little(trailer + 21, 8) || little(trailer + 29, 8))
        return fail("checkpoint type, terminal iteration, FFT, shift or error counters mismatch");

    mpz_t residue, modulus, divisor;
    mpz_inits(residue, modulus, divisor, NULL);
    mpz_import(residue, count, -1, 1, 0, 0, data);
    free(data);
    mpz_setbit(modulus, p);
    mpz_sub_ui(modulus, modulus, 1);
    uint64_t low = little(trailer, 8);
    if ((!stage_two && mpz_cmp_ui(residue, 1) <= 0) || mpz_cmp(residue, modulus) >= 0 ||
        mpz_get_ui(residue) != low ||
        mpz_fdiv_ui(residue, (UINT64_C(1) << 35) - 1) != little(trailer + 8, 5) ||
        mpz_fdiv_ui(residue, (UINT64_C(1) << 36) - 1) != little(trailer + 13, 5))
        return fail("checkpoint residue or checksums mismatch");
    if (!stage_two)
        mpz_sub_ui(residue, residue, 1);
    mpz_gcd(divisor, residue, modulus);
    if (mpz_cmp(divisor, modulus) >= 0)
        printf("%016" PRIX64 " FULL\n", low);
    else
        gmp_printf("%016" PRIX64 " %Zd\n", low, divisor);
    mpz_clears(residue, modulus, divisor, NULL);
    return 0;
}
