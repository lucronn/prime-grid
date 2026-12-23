// Common translation of the physical TF17 masks, clipped to the nine releases.
#define QUARTICBATCH_LIBRARY
#define DENSE_PANEL
#ifdef DUAL_SIGNS
#define DENSE_RELEASES 8
#else
#define BOTH_PARITIES
#define DENSE_RELEASES 9
#endif
#include "prime_norm_window_wheel_quarticbatch.c"
#include <stdlib.h>

enum { HIST = 64, GROUPS = RELEASES+1 };
#ifdef DUAL_SIGNS
static const int starts[GROUPS] = {0, 1, 2, 2, 2, 2, 6, 6, 0};
#else
static const int starts[GROUPS] = {0, 1, 2, 2, 2, 5, 5, 5, 5, 0};
#endif
static int counts[ROWS][GROUPS][HIST];
static int left[GROUPS], right[GROUPS];
static unsigned char seen[UPPER+1];

#ifdef DUAL_SIGNS
// Select the additional rows with a minus-one witness. Every test
// repeats on W_0, so an unavailable slot is fixed across translations.
static void apply_witnesses(void) {
    const int bases[] = {5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61};
    enum { NUM_BASES = sizeof(bases)/sizeof(bases[0]) };
    for (int row = 0; row < ROWS; ++row) {
        int v = multiplier[row], s = sign_row[row];
        if ((v+s)%3 == 0) continue;
        unsigned char witness[NUM_BASES][60];
        for (int i = 0; i < NUM_BASES; ++i) {
            int b = bases[i];
            unsigned char square[61] = {0};
            for (int r = 0; r < b; ++r) square[r*r%b] = 1;
            int y = (int)power(b-2, FIRST, b);
            for (int j = 0; j < b-1; ++j) {
                int value = (y*y*(y*y+s*y+v)+1)%b;
                if (value < 0) value += b;
                witness[i][j] = !square[value];
                int x = (int)power(2, FIRST+j, b);
                int t = (j&1) ? -s : s;
                assert((x*x*(x*x+t*x+v)+1-value)%b == 0);
                y = (b-2)*y%b;
            }
        }
        for (int j = 0; j < width[row]; j += 64) {
            uint64_t *word = &hit[0][row][j/64];
            for (uint64_t mask = ~*word; mask; mask &= mask-1) {
                int bit = __builtin_ctzll(mask);
                int i = 0;
                while (i < NUM_BASES && !witness[i][(j+bit)%(bases[i]-1)]) ++i;
                if (i == NUM_BASES) *word |= UINT64_C(1) << bit;
            }
        }
    }
}
#endif

static void histograms(int d) {
    memset(counts, 0, sizeof(counts));
    for (int row = 0; row < ROWS; ++row) {
        for (int part = 0; part < RELEASES; ++part) {
            int start = part ? ends[part-1] : 0;
            int end = ends[part] < width[row] ? ends[part] : width[row];
            for (int j = start; j < end; j += 64) {
                uint64_t mask = ~(hit[0][row][j/64] | hit[1][row][j/64]);
                if (j+64 > end) mask &= UINT64_MAX >> (j+64-end);
                while (mask) {
                    int pos = j+__builtin_ctzll(mask);
                    ++counts[row][part][pos%d];
                    mask &= mask-1;
                }
            }
        }
        for (int k = 0; k < d; ++k) {
            for (int part = 0; part < RELEASES; ++part) {
                counts[row][RELEASES][k] += counts[row][part][k];
                if (part > starts[part])
                    counts[row][part][k] += counts[row][part-1][k];
            }
        }
    }
}

typedef struct {
    int value, length;
    int points[2*LIMIT];
} Sweep;

static int compare(const void *left_arg, const void *right_arg) {
    return *(const int *)left_arg - *(const int *)right_arg;
}

// A raw hit h modulo step adds either floor(length/step) or one more.
// For the extra copy, count attainable translations in a circular interval.
static void arc(Sweep *s, int h, int step, int d, int begin, int end) {
    int span = end-begin;
    s->value += span/step;
    int rem = span%step;
    int r = (h-begin)%step;
    if (r < 0) r += step;
    int low = (r-rem+step+d)/d;
    int high = r/d;
    int m = step/d;
    if (low > high+m) return;
    int width = high+m-low+1;
    if (width == m) {
        ++s->value;
        return;
    }
    int first = low%m, past = (high+1)%m;
    if (first > past) ++s->value;
    // At the same coordinate process departures before arrivals.
    s->points[s->length++] = 2*first+1;
    s->points[s->length++] = 2*past;
}

static int maximum(Sweep *s) {
    qsort(s->points, s->length, sizeof(int), compare);
    int value = s->value, peak = value;
    for (int j = 0; j < s->length; ++j) {
        value += (s->points[j] & 1) ? 1 : -1;
        if (value > peak) peak = value;
    }
    assert(value == s->value);
    return peak;
}

static void moving(const Result *out, int p, int step, int d, int shared) {
    static Sweep sweep[GROUPS];
    uint64_t total[GROUPS] = {0};
    for (int j = 0; j < GROUPS; ++j)
        sweep[j].value = sweep[j].length = 0;
    if (shared) printf("orbit %d", p);
    for (int i = 0; i < out->count; ++i) {
        int h = out->hit[i] >> STRIKE_BITS;
        if (h >= step) continue;
        int row = lookup[out->hit[i]&STRIKE_MASK];
        assert(row >= 0);
        if (shared) printf(" %u", out->hit[i]);
        for (int j = 0; j < GROUPS; ++j) {
            int end = right[j] < width[row] ? right[j] : width[row];
            if (left[j] >= end) continue;
            arc(&sweep[j], h, step, d, left[j], end);
            if (d <= HIST) {
                total[j] += counts[row][j][h%d];
            } else {
                for (int k = left[j]+(h%d+d-left[j]%d)%d; k < end; k += d)
                    total[j] += 1 & (~(hit[0][row][k/64] | hit[1][row][k/64]) >> (k%64));
            }
        }
    }
    if (shared) putchar('\n');
    printf("mean %d", p);
    for (int j = 0; j < GROUPS; ++j)
        printf(" %" PRIu64 " %d", total[j], maximum(&sweep[j]));
    putchar('\n');
}

static void totals(void) {
    for (int j = 0; j < GROUPS; ++j) {
        int raw = 0, fixed = 0, full = 0;
        for (int row = 0; row < ROWS; ++row) {
            int end = right[j] < width[row] ? right[j] : width[row];
            for (int k = left[j]; k < end; k += 64) {
                uint64_t mask = ~hit[0][row][k/64];
                if (k+64 > end) mask &= UINT64_MAX >> (k+64-end);
                raw += __builtin_popcountll(mask);
                mask &= ~hit[1][row][k/64];
                fixed += __builtin_popcountll(mask);
                full += __builtin_popcountll(mask & ~hit[2][row][k/64]);
            }
        }
        printf("total %d %d %d %d\n", j, raw, fixed, full);
    }
}

int main(int argc, char **argv) {
#ifndef DUAL_SIGNS
    (void)report;
#endif
    if (argc == 2 && !strcmp(argv[1], "--arcs")) {
        int d, m, n;
        while (scanf("%d%d%d", &d, &m, &n) == 3) {
            Sweep s = {0};
            assert(n <= LIMIT);
            for (int j = 0; j < n; ++j) {
                int h, a, b;
                assert(scanf("%d%d%d", &h, &a, &b) == 3);
                arc(&s, h, d*m, d, a, b);
            }
            printf("%d\n", maximum(&s));
        }
        return 0;
    }
    assert(argc == 1);
    uint64_t start = now();
    init();
    for (int j = 0; j < GROUPS; ++j) {
        left[j] = starts[j] ? ends[starts[j]-1] : 0;
        right[j] = j < RELEASES ? ends[j] : ends[RELEASES-1];
    }
    sieve(LOWER);
#ifdef DUAL_SIGNS
    apply_witnesses();
#endif
    int p, step, d, m, shared, previous = 0, checked = 0, ordinal = 0;
    while (scanf("%d%d%d%d%d", &p, &step, &d, &m, &shared) == 5) {
        assert(p > LOWER && p < UPPER && !composite[p] && !seen[p]);
        seen[p] = 1;
        assert(step == period(p) && step == d*m);
        if (m == 1) assert(!previous);
        if (m > 1 && d != previous) {
            assert(d > previous);
            if (d <= HIST) histograms(d);
            previous = d;
        }
        Result out = {0};
        int length = (step+15)&~15;
        filtered(p, FIRST, length, &out, 0);
        if (ordinal++%251 == 0 || shared) {
            Result truth = {0};
            scalar(p, FIRST, length, &truth);
            assert(truth.count == out.count);
            assert(!memcmp(truth.hit, out.hit, out.count*sizeof(uint32_t)));
            ++checked;
        }
        if (m > 1) moving(&out, p, step, d, shared);
        for (int k = 0; k < out.count; ++k) {
            int h = out.hit[k] >> STRIKE_BITS;
            if (h < step) strike(m == 1 ? 1 : 2, lookup[out.hit[k]&STRIKE_MASK], h, step);
        }
    }
    for (int j = LOWER+1; j < UPPER; j += 2) assert(composite[j] || seen[j]);
    printf("checks %d %d\n", ordinal, checked);
    totals();
    printf("elapsed %" PRIu64 "\n", now()-start);
}
