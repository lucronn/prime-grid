// Periodic sieve of X^4 + t X^3 + v X^2 + 1 for all signed v at once.
#include <assert.h>
#include <stdint.h>
#include <stdio.h>

#ifdef EVEN_PANEL
enum { LENGTH = 1 << 20, ROWS = 158, CAP = 238, PLANS = 1, DEEP_PLANS = 1 };
#elif defined(WIDE_PANEL)
enum { LENGTH = 1 << 20, ROWS = 201, CAP = 303, PLANS = 6, DEEP_PLANS = 6 };
#else
enum { LENGTH = 1 << 21, ROWS = 41, CAP = 63, PLANS = 5, DEEP_PLANS = 3 };
#endif
enum {
    FIRST = 83048202, BIN = 4096, BINS = LENGTH/BIN, WORDS = LENGTH/64,
    MAX_P = 1 << 17, QUERIES = 24
};

static uint64_t live[ROWS][WORDS];
static int vlist[ROWS], lookup[2*CAP+1], widths[ROWS][PLANS], probe[QUERIES];
static unsigned char composite[MAX_P+1];

static void setup(void) {
    for (int i = 0; i <= 2*CAP; ++i) lookup[i] = -1;
    for (int i = 0; i < ROWS; ++i) {
        assert(scanf("%d", &vlist[i]) == 1);
#ifdef EVEN_PANEL
        assert(vlist[i]%3 && !(vlist[i]%2) && vlist[i] != 2 && vlist[i] != -2);
#else
        assert(vlist[i]%3 && vlist[i] != -1 && vlist[i]%2);
#endif
        assert(vlist[i] >= -CAP && vlist[i] <= CAP && lookup[CAP+vlist[i]] < 0);
        lookup[CAP+vlist[i]] = i;
        for (int a = 0; a < PLANS; ++a) {
            int *width = &widths[i][a];
            assert(scanf("%d", width) == 1 && *width >= 0 && *width <= LENGTH);
        }
        for (int w = 0; w < WORDS; ++w) live[i][w] = UINT64_MAX;
    }
    for (int i = 0; i < QUERIES; ++i) {
        assert(scanf("%d", &probe[i]) == 1 && probe[i] >= 0 && probe[i] < LENGTH);
    }
    for (int p = 2; p*p <= MAX_P; ++p) {
        if (composite[p]) continue;
        for (int j = p*p; j <= MAX_P; j += p) composite[j] = 1;
    }
}

static inline void mark(int residue, int sign, int p, int start) {
    // sign is t*(-1)^a. The proof requires v+sign = 0 mod 3.
    if (p > 2*CAP && residue > CAP && residue < p-CAP) return;
    int first = residue;
    while (first-p >= -CAP) first -= p;
    for (int v = first; v <= CAP; v += p) {
        int i = lookup[CAP+v];
        if (i < 0 || (v+sign)%3) continue;
        for (int j = start; j < LENGTH; j += p-1) {
            live[i][j/64] &= ~(UINT64_C(1) << (j%64));
        }
    }
}

static void sieve(int p) {
    int y = 1, square = 1, inverse = 1;
    int start = (p-1-FIRST%(p-1))%(p-1);
    for (int a = 0; a < p-1; ++a) {
        int center = p-square-inverse;
        if (center < 0) center += p;
        int low = center-y;
        if (low < 0) low += p;
        int high = center+y;
        if (high >= p) high -= p;
        mark(low, 1, p, start);
        mark(high, -1, p, start);
        y = p-2*y;
        if (y < 0) y += p;
        square *= 4;
        if (square >= 2*p) square -= 2*p;
        if (square >= p) square -= p;
        inverse = (inverse + ((-(inverse & 3)*(p & 3)) & 3)*p)/4;
        if (++start == p-1) start = 0;
    }
    assert(y == 1 && square == 1 && inverse == 1);
}

static void count(int stage) {
    const uint64_t even = UINT64_C(0x5555555555555555);
    for (int i = 0; i < ROWS; ++i) {
        int plans = stage == 251 ? PLANS : DEEP_PLANS;
        for (int plan = 0; plan < plans; ++plan) {
            int length = widths[i][plan];
            if (!length) continue;
            printf("%d %d %d", stage, i, plan);
            for (int j = 0; j < length; j += BIN) {
                int even_count = 0, odd_count = 0;
                for (int k = j; k < length && k < j+BIN; k += 64) {
                    uint64_t word = live[i][k/64];
                    if (length-k < 64) word &= UINT64_MAX >> (64-(length-k));
                    even_count += __builtin_popcountll(word & even);
                    odd_count += __builtin_popcountll(word & ~even);
                }
                printf(" %d %d", even_count, odd_count);
            }
            putchar('\n');
        }
        printf("probe %d %d", stage, i);
        for (int j = 0; j < QUERIES; ++j) {
            int index = probe[j];
            printf(" %d", (int)((live[i][index/64] >> (index%64)) & 1));
        }
        putchar('\n');
    }
}

int main(void) {
    setup();
    const int stages[] = {251, 1 << 14, MAX_P};
    int from = 5;
    for (int i = 0; i < 3; ++i) {
        for (int p = from; p <= stages[i]; p += 2) {
            if (!composite[p]) sieve(p);
        }
        count(stages[i]);
        from = stages[i]+1;
        if (from % 2 == 0) from++;
    }
    return 0;
}
