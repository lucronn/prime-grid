// Emit clipped orbit strikes on two disjoint bands sharing one TF17 bitmap.
#define QUARTICBATCH_LIBRARY
#include "prime_norm_window_wheel_quarticbatch.c"

int main(void) {
    init();
    sieve(LOWER);
    int p, previous = LOWER;
    uint64_t start = now(), tested[2] = {0}, entries[2] = {0};
    while (scanf("%d", &p) == 1) {
        assert(previous < p && p < 2*UPPER);
        previous = p;
        int band = p > UPPER;
        int step = period(p);
        Result out = {0};
        filtered(p, FIRST, (step+15)&~15, &out, 0);
        tested[band] += step;
        printf("orbit %d %d", p, step);
        for (int i = 0; i < out.count; ++i) {
            int j = out.hit[i] >> 7;
            if (j >= step) continue;
            ++entries[band];
            int row = lookup[out.hit[i]&127];
            strike(1+band, row, j, step);
            printf(" %u", out.hit[i]);
        }
        putchar('\n');
    }
    printf("cost %" PRIu64 " %" PRIu64 " %" PRIu64 " %" PRIu64
           " %" PRIu64 " %" PRIu64 " %" PRIu64 "\n",
           tested[0], tested[1], entries[0], entries[1], contacts[1], contacts[2], now()-start);
    report();
    return 0;
}

