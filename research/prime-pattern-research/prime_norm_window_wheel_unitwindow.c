// Finite multiplier exposures and a one-root reflected sieve.
#define main legacy_tf17
#include "prime_norm_window_wheel_unitsieve.c"
#undef main
#include <math.h>
#include <stdlib.h>

enum { CELLS = 8, EXTENT = 1 << 19 };
static int first_row[EXTENT], link_row[ROWS], root[ROWS];
static int period_masks[48][8];
static uint64_t masks[8][3][CELLS];
static int before[ROWS][CELLS];
static double misses[ROWS][CELLS], parity_misses[ROWS][2];
static double adjustment[2048];

static int gcd_int(int a, int b) {
    while (b) {
        int remainder = a % b;
        a = b;
        b = remainder;
    }
    return a;
}

static int lcm_int(int a, int b) {
    return (a/gcd_int(a, b))*b;
}

static int cell(int r, int m) {
    if (r%4 == 0) return -1;
    int parity = !(r%2), product = (m*(r >> parity))%8;
    return 4*parity + 2*(r%3 == 0) + (product == 3 || product == 5);
}

static void prepare(void) {
    for (int m = 1; m < 2048; m += 2) {
        int count = 0;
        for (int j = 0; j < m; ++j) count += gcd_int(m, j) == 1;
        adjustment[m] = (double)m/count;
    }
    for (int m = 1; m < 8; m += 2) {
        for (int r = 0; r < 48; ++r) period_masks[r][m] = cell(r, m);
        for (int j = 0; j < 192; ++j) {
            int c = period_masks[(FIRST+j)%48][m];
            if (c >= 0) masks[m][j/64][c] |= UINT64_C(1) << (j%64);
        }
    }
    memset(first_row, -1, sizeof(first_row));
}

static int total(int i, int c) {
    int result = 0, m = kvalue[i]/2;
    for (int w = 0; w < WORDS; ++w) {
        result += __builtin_popcountll(live[i][w] & masks[m%8][w%3][c]);
    }
    return result;
}

static void begin_band(void) {
    for (int i = 0; i < ROWS; ++i) {
        for (int c = 0; c < CELLS; ++c) {
            before[i][c] = total(i, c);
            misses[i][c] = 1;
        }
        parity_misses[i][0] = parity_misses[i][1] = 1;
    }
}

static void report(void) {
    for (int c = 0; c < CELLS; ++c) {
        int start = 0, stop = 0;
        double broad = 0, narrow = 0;
        for (int i = 0; i < ROWS; ++i) {
            start += before[i][c];
            stop += total(i, c);
            broad += before[i][c]*(1-parity_misses[i][c/4]);
            narrow += before[i][c]*(1-misses[i][c]);
        }
        printf("cell %d %d %d %.12f %.12f\n", c, start, stop, broad, narrow);
    }
}

struct Prime {
    int p, d, e, square, sign[2], possible[2], three;
};

static void rates(struct Prime q, int m, double *parity, double *prob) {
    int d0 = q.d/(q.d & -q.d), e0 = q.e/(q.e & -q.e);
    int residual = e0/gcd_int(e0, m);
    if (d0 % residual || gcd_int(m, d0/residual) != 1) return;
    int common = residual == 1 && q.e%4 != 0;
    if (!q.square && !common) return;
    double mass = (common ? 1 : 2)*adjustment[gcd_int(m, d0)]/q.d;
    for (int s = 0; s <= 1; ++s) {
        if (!q.possible[s]) continue;
        parity[s] = mass*gcd_int(q.d, 2 << s);
        for (int c = 4*s; c < 4*s+4; ++c) {
            double factor = 1;
            if (q.three == 1) factor = c & 2 ? 3 : 0;
            if (q.three == 2) factor = c & 2 ? 0 : 1.5;
            if (q.sign[s]) factor *= q.sign[s] == (c & 1 ? -1 : 1) ? 2 : 0;
            prob[c] = parity[s]*factor;
            assert(prob[c] >= 0 && prob[c] <= 1.00000000001);
        }
    }
}

static void validate(struct Prime q) {
    // Enumerate both signs together by the direct integer norm.
    for (int m = 1; m <= 37; m += 2) {
        if (m%3 == 0) continue;
        int u = 2, v = 1;
        for (int k = 0; k < 2*m; ++k) {
            int next_value = (u+v)%q.p;
            u = v;
            v = next_value;
        }
        double parity[2] = {0}, prob[CELLS] = {0};
        rates(q, m, parity, prob);
        int n[CELLS] = {0}, hits[CELLS] = {0}, x = 1;
        int length = lcm_int(48, lcm_int(q.d, m));
        for (int r = 0; r < length; ++r) {
            int c = period_masks[r%48][m%8];
            if (c >= 0 && gcd_int(r, m) == 1) {
                n[c]++;
                hits[c] += (x*x+u*x+1)%q.p == 0;
            }
            x = (x+x)%q.p;
        }
        for (int c = 0; c < CELLS; ++c) {
            assert(n[c] && fabs(n[c]*prob[c]-hits[c]) < 1e-7);
        }
        for (int s = 0; s < 2; ++s) {
            int size = 0, count = 0;
            for (int c = 4*s; c < 4*s+4; ++c) {
                size += n[c];
                count += hits[c];
            }
            assert(fabs(size*parity[s]-count) < 1e-7);
        }
    }
}

static int process(struct Prime q) {
    if (!q.possible[0] && !q.possible[1]) return 0;
    int64_t t = q.square, step = (t*t)%q.p;
    int64_t value = t;
    int active = 0;
    for (int i = 0, m = 1; i < ROWS; ++i) {
        int input = kvalue[i]/2;
        while (m < input) {
            value = (value*step)%q.p;
            m += 2;
        }
        double parity[2] = {0}, prob[CELLS] = {0};
        rates(q, input, parity, prob);
        if (parity[0] == 0 && parity[1] == 0) continue;
        for (int c = 0; c < CELLS; ++c) misses[i][c] *= 1-prob[c];
        for (int s = 0; s < 2; ++s) parity_misses[i][s] *= 1-parity[s];
        // Inert hits require t^(2m) = +/-1, determined by E.
        int target = q.square ? q.p-(int)value : (q.e%2 ? q.p-1 : 1);
        root[active++] = target;
        link_row[i] = first_row[target];
        first_row[target] = i;
    }
    if (!active) return 0;
    int x = 1;
    for (int j = 0; j < q.d; ++j) {
        for (int i = first_row[x]; i >= 0; i = link_row[i]) {
            strike(i, j, q.d);
            if (j && 2*j != q.d) strike(i, q.d-j, q.d);
        }
        x += x;
        if (x >= q.p) x -= q.p;
    }
    assert(x == 1);
    for (int i = 0; i < active; ++i) first_row[root[i]] = -1;
    return q.d;
}

int main(void) {
    initialize();
    prepare();
    static unsigned char composite[EXTENT+1];
    for (int p = 2; p*p <= EXTENT; ++p) {
        if (composite[p]) continue;
        for (int j = p*p; j <= EXTENT; j += p) composite[j] = 1;
    }
    for (int p = 7; p <= LIMIT; p += 2) {
        if (!composite[p]) sieve_prime(p);
    }
    count_stage(6);
    int low = 17, checks = 0, active = 0, expected = 7;
    uint64_t steps = 0;
    begin_band();
    struct Prime q;
    while (scanf("%d %d %d %d %d %d %d %d %d", &q.p, &q.d, &q.e, &q.square,
                 &q.sign[0], &q.sign[1], &q.possible[0], &q.possible[1], &q.three) == 9) {
        if (q.p < LIMIT) {
            validate(q);
            checks++;
            continue;
        }
        if (expected == 7) expected = LIMIT+1;
        while (expected <= EXTENT && composite[expected]) ++expected;
        assert(q.p == expected && q.p <= EXTENT);
        ++expected;
        if (q.p > (2 << low)) {
            report();
            count_stage(low-10);
            printf("work %d %d %" PRIu64 "\n", low, active, steps);
            ++low;
            begin_band();
            active = 0; steps = 0;
        }
        int cost = process(q);
        active += cost > 0;
        steps += cost;
    }
    while (expected <= EXTENT && composite[expected]) ++expected;
    assert(expected == EXTENT+1 && low == 18);
    report();
    count_stage(8);
    printf("work %d %d %" PRIu64 "\n", low, active, steps);
    printf("validated %d\n", checks);
    for (int i = 0; i < queries; ++i) printf("probe %d\n", flags[i]);
    return 0;
}
