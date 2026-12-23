// Sieve the Lucas panel by modular recurrence and exact residue classes.
#include <assert.h>
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

enum {
    FIRST = 166096404, LAST = 166374058, LENGTH = LAST - FIRST + 1,
    WORDS = (LENGTH + 63) / 64, BINS = (LENGTH + 4095) / 4096,
    ROWS = 683, LIMIT = 1 << 17, STAGES = 7, MAX_CHECKS = 33000
};
static const int cutoffs[] = {5, 31, 127, 1 << 14, 1 << 15, 1 << 16, LIMIT};
static uint64_t live[ROWS][WORDS];
static int kvalue[ROWS], weight[ROWS], next[ROWS], head[LIMIT];
static int queries, row[MAX_CHECKS], col[MAX_CHECKS], flags[MAX_CHECKS];

static inline void strike(int i, int j, int period) {
    int offset = j - FIRST % period;
    if (offset < 0) offset += period;
    for (; offset < LENGTH; offset += period) {
        live[i][offset / 64] &= ~(UINT64_C(1) << (offset % 64));
    }
}

static void initialize(void) {
    for (int i = 0; i < ROWS; ++i) {
        int k = 0;
        assert(scanf("%d %d", &k, &weight[i]) == 2);
        assert(k == 12*(i/2) + (i % 2 ? 10 : 2) && weight[i] > 0);
        kvalue[i] = k;
        for (int w = 0; w < WORDS; ++w) {
            live[i][w] = UINT64_C(0xeeeeeeeeeeeeeeee);
        }
        live[i][WORDS-1] &= UINT64_MAX >> (64*WORDS-LENGTH);
        int m = k/2;
        for (int d = 5; d*d <= m; d += 2) {
            if (m % d != 0) continue;
            strike(i, 0, d);
            while (m % d == 0) m /= d;
        }
        if (m > 1) strike(i, 0, m);
    }
    assert(scanf("%d", &queries) == 1 && queries <= MAX_CHECKS);
    for (int i = 0; i < queries; ++i) {
        assert(scanf("%d %d", &row[i], &col[i]) == 2);
        assert(0 <= row[i] && row[i] < ROWS && 0 <= col[i] && col[i] < LENGTH);
    }
}

static void sieve_prime(int p) {
    // V_0=2, V_2=3, V_(j+2)=3 V_j - V_(j-2) at even j.
    memset(head, -1, (size_t)p * sizeof(*head));
    int previous = 2, current = 3, i = 0;
    for (int j = 2; j <= kvalue[ROWS-1]; j += 2) {
        if (j == kvalue[i]) {
            next[i] = head[current];
            head[current] = i++;
        }
        int value = 3*current - previous;
        if (value < 0) value += p;
        if (value >= p) value -= p;
        if (value >= p) value -= p;
        previous = current;
        current = value;
    }
    assert(i == ROWS);
    // V_k^2 - 4 = 5 F_k^2. A nonsplit prime requires F_k = 0 mod p.
    if ((p % 5 == 2 || p % 5 == 3) && head[2] < 0 && head[p-2] < 0) return;
    const int period = p-1;
    int x = 1, y = 1;
    for (int j = 0; j <= period/2; ++j) {
        int target = p-x-y;
        if (target < 0) target += p;
        for (int index = head[target]; index >= 0; index = next[index]) {
            strike(index, j, period);
            if (j != 0 && 2*j != period) strike(index, period-j, period);
        }
        x += x;
        if (x >= p) x -= p;
        y = (y + (y & 1)*p) / 2;
    }
}

static void count_stage(int stage) {
    uint64_t counts[BINS][3] = {0}, corrections[BINS] = {0};
    for (int i = 0; i < ROWS; ++i) {
        for (int w = 0; w < WORDS; ++w) {
            uint64_t bits = live[i][w];
            for (int j = 1; j <= 3; ++j) {
                uint64_t mask = UINT64_C(0x1111111111111111) << j;
                counts[w/64][j-1] += __builtin_popcountll(bits & mask);
            }
            corrections[w/64] += (uint64_t)weight[i] * __builtin_popcountll(bits);
        }
    }
    for (int j = 0; j < BINS; ++j) {
        printf("%d %d %" PRIu64 " %" PRIu64 " %" PRIu64 " %" PRIu64 "\n",
               stage, j, counts[j][0], counts[j][1], counts[j][2], corrections[j]);
    }
    for (int i = 0; i < queries; ++i) {
        uint64_t bits = live[row[i]][col[i]/64];
        if ((bits >> (col[i]%64)) & 1) flags[i] |= 1 << stage;
    }
}

int main(void) {
    static unsigned char composite[LIMIT+1];
    initialize();
    for (int p = 2; p*p <= LIMIT; ++p) {
        if (composite[p]) continue;
        for (int j = p*p; j <= LIMIT; j += p) composite[j] = 1;
    }
    int from = 7;
    for (int s = 0; s < STAGES; ++s) {
        for (int p = from; p <= cutoffs[s]; ++p) {
            if (!composite[p]) sieve_prime(p);
        }
        count_stage(s);
        from = cutoffs[s]+1;
    }
    for (int i = 0; i < queries; ++i) printf("%d\n", flags[i]);
    return 0;
}
