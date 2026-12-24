/* Generate random-access decimal windows for group 23,458 on GitHub Pages. */
#include <errno.h>
#include <gmp.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>

enum { BLOCK = 3 * (1 << 22), TILE = 1 << 18, WINDOW = 16 };

/* A window may cross a tile edge. Keep the following 15 digits in each tile. */
static int write_tile(const char *dir, int start, const char *plus) {
    char path[1024];
    int index = start / TILE;
    int size = snprintf(path, sizeof path, "%s/%d.js", dir, index);
    if (size < 0 || size >= (int)sizeof path) return 0;
    FILE *file = fopen(path, "w");
    if (!file) return 0;
    int count = BLOCK - 1 - start;
    if (count > TILE + WINDOW - 1) count = TILE + WINDOW - 1;
    int written = fprintf(file, "registerMirror(%d,\"%.*s\");\n", index, count, plus + start);
    return fclose(file) == 0 && written > count;
}

int main(int argc, char **argv) {
    if (argc != 2) {
        fprintf(stderr, "Usage: %s output-directory\n", argv[0]);
        return 1;
    }
    if (mkdir(argv[1], 0755) != 0 && errno != EEXIST) {
        perror(argv[1]);
        return 1;
    }
    /* Double the exponent of (22+646 sqrt(2)) using its two conjugates.
       At each step the radical coefficient multiplies by their sum. */
    mpz_t trace, norm, plus, minus;
    mpz_inits(trace, norm, plus, minus, NULL);
    mpz_set_ui(trace, 44);
    mpz_set_si(norm, 22*22 - 2*646*646);
    mpz_set_ui(plus, 4*646);
    for (int i = 0; i < 22; ++i) {
        mpz_mul(plus, plus, trace);
        mpz_mul(trace, trace, trace);
        mpz_submul_ui(trace, norm, 2);
        mpz_mul(norm, norm, norm);
    }
    mpz_ui_pow_ui(minus, 10, BLOCK);
    mpz_sub(minus, minus, plus);
    char *a = mpz_get_str(NULL, 10, minus);
    char *b = malloc(BLOCK + 2);
    mpz_clears(trace, norm, minus, NULL);
    if (!a || !b || strlen(a) != BLOCK || mpz_sizeinbase(plus, 10) > BLOCK) return 1;
    if (gmp_snprintf(b, BLOCK + 2, "%0*Zd", BLOCK, plus) != BLOCK) return 1;
    mpz_clear(plus);
    if (strlen(b) != BLOCK || strspn(b, "0") != 121291 ||
        a[BLOCK-1] != '2' || b[BLOCK-1] != '8') return 1;
    for (int i = 0; i < BLOCK-1; ++i) {
        if ((a[i]-'0') + (b[i]-'0') != 9) {
            fprintf(stderr, "Mirror check failed at offset %d\n", i);
            return 1;
        }
    }
    for (int start = 0; start < BLOCK-1; start += TILE) {
        if (!write_tile(argv[1], start, b)) {
            fprintf(stderr, "Could not write mirror tile %d\n", start/TILE);
            return 1;
        }
    }
    printf("Verified %d column sums, followed by %c + %c.\n", BLOCK-1, a[BLOCK-1], b[BLOCK-1]);
    free(a);
    free(b);
    return 0;
}
