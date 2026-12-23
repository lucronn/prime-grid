// A disjoint sieve band with direct Lucas roots and full Fermat periods.
#define main tf17_main
#include "prime_norm_window_wheel_unitsieve.c"
#undef main

enum { UPPER = 2*LIMIT, GROUPS = 16 };
static int bucket[UPPER], chain[2*ROWS], targets[2*ROWS];
static unsigned char is_content[ROWS];
static uint64_t ordinary[ROWS][WORDS], content[ROWS][WORDS];
static int witness[8][2][2];

static void install(int row_id, int branch, int root) {
    int key = 2*row_id + branch;
    targets[key] = root;
    chain[key] = bucket[root];
    bucket[root] = key;
}

static int roots(int p, int delta) {
    // F_0,F_2 and V_0,V_2, with second-order steps of size two.
    int f = 0, f2 = 1, v = 2, v2 = 3, i = 0;
    for (int k = 2; k <= kvalue[ROWS-1]; k += 2) {
        if (k == kvalue[i]) {
            is_content[i] = f2 == 0;
            if (delta || !f2) {
                int s = (int)((int64_t)f2*delta % p);
                int x = p-v2+s, y = p-v2-s;
                if (x >= p) x -= p;
                if (y < 0) y += p;
                x = (x + (x & 1)*p)/2;
                y = (y + (y & 1)*p)/2;
                assert((int64_t)x*y % p == 1);
                install(i, 0, x);
                if (x != y) install(i, 1, y);
            }
            ++i;
        }
        int nf = (3*f2-f+p) % p;
        int nv = (3*v2-v+p) % p;
        f = f2; f2 = nf;
        v = v2; v2 = nv;
    }
    assert(i == ROWS);
    return delta || bucket[1] >= 0 || bucket[p-1] >= 0;
}

static void examine(int p, int delta, int allowed) {
    if (!roots(p, delta)) return;
    int x = 1, period = p-1, first = FIRST % period;
    for (int j = 0; j < period; ++j) {
        for (int key = bucket[x]; key >= 0; key = chain[key]) {
            int i = key/2;
            int offset = j-first;
            if (offset < 0) offset += period;
            for (; offset < LENGTH; offset += period) {
                int w = offset/64;
                uint64_t bit = UINT64_C(1) << (offset%64);
                if (!(live[i][w] & bit)) continue;
                int even = (offset & 1) == 0;
                int g = is_content[i];
                if (!g) {
                    assert(delta && (allowed & (1 << even)));
                    assert(p%8 != 7 && !(even && p%8 == 3) && !(!even && p%8 == 5));
                    ordinary[i][w] |= bit;
                } else {
                    content[i][w] |= bit;
                }
                if (!witness[p%8][even][g]) {
                    printf("hit %d %d %d %d\n", p, FIRST+offset, kvalue[i], g);
                    witness[p%8][even][g] = 1;
                }
            }
        }
        x += x;
        if (x >= p) x -= p;
    }
    assert(x == 1);
    for (int i = 0; i < ROWS; ++i) {
        if (!delta && !is_content[i]) continue;
        bucket[targets[2*i]] = -1;
        if (!is_content[i]) bucket[targets[2*i+1]] = -1;
    }
}

static void summarize(void) {
    uint64_t totals[GROUPS][3][4] = {0};
    for (int i = 0; i < ROWS; ++i) {
        for (int w = 0; w < WORDS; ++w) {
            uint64_t initial = live[i][w];
            uint64_t a = ordinary[i][w], b = content[i][w];
            assert(((a | b) & ~initial) == 0);
            for (int j = 1; j <= 3; ++j) {
                uint64_t mask = UINT64_C(0x1111111111111111) << j;
                uint64_t *t = totals[GROUPS*i/ROWS][j-1];
                t[0] += __builtin_popcountll(mask & initial);
                t[1] += __builtin_popcountll(mask & a);
                t[2] += __builtin_popcountll(mask & b);
                t[3] += __builtin_popcountll(mask & a & b);
            }
            live[i][w] &= ~(a | b);
        }
    }
    for (int i = 0; i < GROUPS; ++i) {
        for (int j = 0; j < 3; ++j) {
            uint64_t *t = totals[i][j];
            printf("group %d %d %" PRIu64 " %" PRIu64 " %" PRIu64 " %" PRIu64 "\n",
                   i, j, t[0], t[1], t[2], t[3]);
        }
    }
}

int main(void) {
    initialize();
    static unsigned char composite[UPPER+1];
    for (int p = 2; p*p <= UPPER; ++p) {
        if (composite[p]) continue;
        for (int j = p*p; j <= UPPER; j += p) composite[j] = 1;
    }
    for (int p = 7; p <= LIMIT; p += 2) {
        if (!composite[p]) sieve_prime(p);
    }
    count_stage(6);
    memset(bucket, -1, sizeof(bucket));
    for (int p = LIMIT+1; p <= UPPER; p += 2) {
        if (composite[p]) continue;
        int q, delta, allowed;
        assert(scanf("%d %d %d", &q, &delta, &allowed) == 3 && q == p);
        assert(delta ? (int64_t)delta*delta % p == 5 : (p%5 == 2 || p%5 == 3));
        examine(p, delta, allowed);
    }
    summarize();
    count_stage(7);
    for (int i = 0; i < queries; ++i) printf("probe %d\n", flags[i]);
    return 0;
}
