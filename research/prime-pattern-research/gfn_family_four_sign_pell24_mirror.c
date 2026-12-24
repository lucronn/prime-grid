/* Generate random-access decimal windows for group 23,458 on GitHub Pages. */
#include <errno.h>
#include <gmp.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>

enum {
    BLOCK = 3 * (1 << 22), DIGITS = 100002636, HEAD = DIGITS - 2 * BLOCK,
    TILE = 1 << 17, WINDOW = 16
};

/* A window may cross a tile edge. Keep the following 15 digits in each tile. */
static int write_tile(const char *dir, int start, const char *minus, const char *plus) {
    char path[1024];
    int index = start / TILE;
    int size = snprintf(path, sizeof path, "%s/pair-%d.js", dir, index);
    if (size < 0 || size >= (int)sizeof path) return 0;
    FILE *file = fopen(path, "w");
    if (!file) return 0;
    int count = DIGITS - start;
    if (count > TILE + WINDOW - 1) count = TILE + WINDOW - 1;
    fprintf(file, "registerPair(%d,\"%.*s\"", index, count, minus + start);
    if (memcmp(minus + start, plus + start, count) != 0)
        fprintf(file, ",\"%.*s\"", count, plus + start);
    fputs(");\n", file);
    int ok = !ferror(file);
    return fclose(file) == 0 && ok;
}

/* Write B = 10^BLOCK, T = 834148^m, V = 4Y. The high part above B² is
   (BT - sign*V/2)² + (V/2)². The low part is 1 + sign*BV, so the
   negative row borrows one unit from the high part. */
static char *expand(mpz_srcptr bt, mpz_srcptr v, mpz_srcptr base, int sign) {
    mpz_t high, half, middle;
    mpz_inits(high, half, middle, NULL);
    mpz_divexact_ui(half, v, 2);
    if (sign < 0) {
        mpz_add(high, bt, half);
        mpz_sub(middle, base, v);
    } else {
        mpz_sub(high, bt, half);
        mpz_set(middle, v);
    }
    mpz_mul(high, high, high);
    mpz_addmul(high, half, half);
    if (sign < 0) mpz_sub_ui(high, high, 1);

    char *row = malloc(DIGITS + 1);
    if (!row || mpz_sizeinbase(high, 10) > HEAD + 1 ||
        strlen(mpz_get_str(row, 10, high)) != HEAD ||
        gmp_snprintf(row + HEAD, BLOCK + 1, "%0*Zd", BLOCK, middle) != BLOCK) {
        free(row);
        row = NULL;
    } else {
        memset(row + HEAD + BLOCK, '0', BLOCK - 1);
        row[DIGITS - 1] = '1';
        row[DIGITS] = '\0';
    }
    mpz_clears(high, half, middle, NULL);
    return row;
}

/* One-based inclusive positions. Check maximality at both ends as well. */
struct run { int first, last; };

static int check_runs(const char *a, const char *b, const struct run *runs,
                      size_t count, int minimum, int expected, int equal) {
    const char *kind = equal ? "equal pairs" : "sums of nine";
    size_t found = 0;
    int length = 0, total = 0;
    for (int pos = 1; pos <= DIGITS+1; ++pos) {
        int x = a[pos-1] - '0', y = b[pos-1] - '0';
        if (pos <= DIGITS && (equal ? x == y : x + y == 9)) {
            ++length;
            ++total;
            continue;
        }
        if (length >= minimum) {
            if (found == count || runs[found].first != pos-length || runs[found].last != pos-1)
                return 0;
            printf("Verified %d %s at %d through %d.\n", length, kind, pos-length, pos-1);
            ++found;
        }
        length = 0;
    }
    printf("Found %d %s across %d columns.\n", total, kind, DIGITS);
    return found == count && total == expected;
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
    mpz_t trace, norm, v, base;
    mpz_inits(trace, norm, v, base, NULL);
    mpz_set_ui(trace, 44);
    mpz_set_si(norm, 22*22 - 2*646*646);
    mpz_set_ui(v, 4*646);
    for (int i = 0; i < 22; ++i) {
        mpz_mul(v, v, trace);
        mpz_mul(trace, trace, trace);
        mpz_submul_ui(trace, norm, 2);
        mpz_mul(norm, norm, norm);
    }
    mpz_clear(trace);
    mpz_ui_pow_ui(base, 10, BLOCK);
    if (mpz_sgn(v) <= 0 || mpz_cmp(v, base) >= 0 || !mpz_even_p(v)) return 1;
    mpz_mul(norm, norm, base);
    char *a = expand(norm, v, base, -1);
    char *b = expand(norm, v, base, 1);
    mpz_clears(norm, v, base, NULL);
    const struct run nines[] = {
        {28975975, 28975981}, {49670989, 49913570},
        {56961356, 56961362}, {HEAD+1, HEAD+BLOCK-1}
    };
    const struct run matches[] = {
        {1, 24956785}, {36685834, 36685841},
        {HEAD-BLOCK+1, HEAD-1}, {HEAD+BLOCK+1, DIGITS}
    };
    if (!a || !b || a[HEAD-1] != '1' || b[HEAD-1] != '2' ||
        a[24956785] != '8' || b[24956785] != '4' || strspn(b + HEAD, "0") != 121291 ||
        a[HEAD+BLOCK-1] != '2' || b[HEAD+BLOCK-1] != '8' ||
        !check_runs(a, b, nines, sizeof nines / sizeof nines[0], 7, 16533189, 0) ||
        !check_runs(a, b, matches, sizeof matches / sizeof matches[0], 8, 53825551, 1)) {
        fprintf(stderr, "Decimal expansion failed verification\n");
        return 1;
    }
    for (int start = 0; start < DIGITS; start += TILE) {
        if (!write_tile(argv[1], start, a, b)) {
            fprintf(stderr, "Could not write mirror tile %d\n", start/TILE);
            return 1;
        }
    }
    printf("Wrote both %d-digit rows.\n", DIGITS);
    free(a);
    free(b);
    return 0;
}
