/* Use the signed TF17 sieve unchanged, reporting final counts by lane. */
#define main signed_panel_main
#include "prime_norm_window_wheel_signedfold.c"
#undef main

int main(void) {
    prepare();
    for (int p = 5; p <= LAST; p += 2) {
        if (!composite[p]) sieve_prime(p);
    }
    int count;
    if (scanf("%d", &count) != 1 || count < 0 || count > 10000) abort();
    for (int i = 0; i < count; i++) {
        int u, period, residue;
        if (scanf("%d%d%d", &u, &period, &residue) != 3) abort();
        if (period <= 0 || period > 192 || residue < 0 || residue >= period) abort();
        clear_class(u, period, residue);
    }
    for (int u = -TOP; u <= TOP; u += 6) {
        Row *line = row(u);
        int width = line->width[0];
        if (!width) continue;
        printf("%d", u);
        for (int i = 0; i < width; i += BAND) {
            int stop = i+BAND < width ? i+BAND : width;
            int live = stop-i;
            for (int j = i; j < stop; j += 64) {
                uint64_t mask = line->struck[j/64];
                if (stop-j < 64) mask &= (UINT64_C(1) << (stop-j))-1;
                live -= __builtin_popcountll(mask);
            }
            printf(" %d", live);
        }
        putchar('\n');
    }
    check();
    return 0;
}
