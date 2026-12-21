/* Build the decimal display once, outside the browser. Requires GMP. */
#include <gmp.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <errno.h>

enum { EXPONENT = 332268407, DIGITS = 100022758, WIDTH = 10000, TILE = 1000 };

static int write_tile(const char *directory, const char *digits, int step, int col, int row) {
    char path[1024];
    int length = snprintf(path, sizeof path, "%s/%d-%d-%d.js", directory, step, col, row);
    if (length < 0 || (size_t)length >= sizeof path) return 0;
    FILE *file = fopen(path, "w");
    if (!file) return 0;

    /* Indexing starts at the most significant digit. Coarser levels copy
       the upper-left digit of each square, without interpolating colors. */
    fprintf(file, "registerTile(%d,%d,%d,\"", step, col, row);
    int left = col * TILE * step;
    char line[TILE];
    for (int y = row * TILE * step; y < (row + 1) * TILE * step; y += step) {
        int start = y * WIDTH + left;
        if (start >= DIGITS) break;
        int count = 0;
        for (int x = left; x < WIDTH && count < TILE && y * WIDTH + x < DIGITS; x += step) {
            line[count++] = digits[y * WIDTH + x];
        }
        fwrite(line, 1, count, file);
    }
    fputs("\");\n", file);
    int ok = !ferror(file);
    return fclose(file) == 0 && ok;
}

int main(int argc, char **argv) {
    if (argc != 2) {
        fprintf(stderr, "Usage: %s output-directory\n", argv[0]);
        return 1;
    }
    if (mkdir(argv[1], 0755) && errno != EEXIST) {
        perror(argv[1]);
        return 1;
    }
    mpz_t candidate;
    mpz_init_set_ui(candidate, 1);
    mpz_mul_2exp(candidate, candidate, EXPONENT);
    mpz_sub_ui(candidate, candidate, 1);
    char *digits = mpz_get_str(NULL, 10, candidate);
    mpz_clear(candidate);
    if (!digits || strlen(digits) != DIGITS) {
        fprintf(stderr, "Unexpected digit count\n");
        free(digits);
        return 1;
    }

    int count = 0;
    for (int step = 1; step <= 16; step *= 2) {
        for (int row = 0; row * TILE * step * WIDTH < DIGITS; row++) {
            for (int col = 0; col * TILE * step < WIDTH; col++) {
                if (!write_tile(argv[1], digits, step, col, row)) {
                    fprintf(stderr, "Could not write tile %d-%d-%d\n", step, col, row);
                    free(digits);
                    return 1;
                }
                count++;
            }
        }
    }
    printf("Built %d tiles for %d digits. First %.20s, last %s.\n",
           count, DIGITS, digits, digits + DIGITS - 20);
    free(digits);
    return 0;
}
