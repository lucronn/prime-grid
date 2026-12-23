// Emit all shared quartic progressions, ordered by residual prime base.
#define QUARTICBATCH_LIBRARY
#define DENSE_PANEL
#define DUAL_SIGNS
#include "prime_norm_window_wheel_quarticbatch.c"

int main(void) {
    (void)init;
    (void)sieve;
    int p, step, shared, checked = 0, total = 0;
    uint64_t phases = 0;
    while (scanf("%d%d%d", &p, &step, &shared) == 3) {
        assert(p > LOWER && p < (1 << 19));
        assert(period(p) == step);
        if (!shared) continue;
        Result out = {0};
        int length = (step+15)&~15;
        filtered(p, 0, length, &out, 0);
        phases += step;
        if (total++%79 == 0 || p == 214607 || p == 275923 || p == 470597) {
            Result reference = {0};
            scalar(p, 0, length, &reference);
            assert(out.count == reference.count);
            assert(!memcmp(out.hit, reference.hit, out.count*sizeof(uint32_t)));
            ++checked;
        }
        printf("%d", p);
        for (int i = 0; i < out.count; ++i) {
            if ((int)(out.hit[i] >> STRIKE_BITS) < step)
                printf(" %u", out.hit[i]);
        }
        putchar('\n');
    }
    printf("checks %d %d %" PRIu64 "\n", total, checked, phases);
    return 0;
}
