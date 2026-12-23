// Reuse the certified window and scalar implementations with variable batch starts.
#define QUARTICSTRIP_LIBRARY
#include "prime_norm_window_wheel_quarticstrip.c"

#ifdef DENSE_PANEL
#ifndef DENSE_RELEASES
#define DENSE_RELEASES 10
#endif
#ifdef DUAL_SIGNS
enum { ROWS = 633, RELEASES = DENSE_RELEASES };
#elif defined(BOTH_PARITIES)
enum { ROWS = 317, RELEASES = DENSE_RELEASES };
#else
enum { ROWS = 159, RELEASES = DENSE_RELEASES };
#endif
#else
enum { ROWS = 41, RELEASES = 20 };
#endif
enum {
    WORDS = LENGTH/64, BIN = 4096, STRIKE_MASK = (1 << STRIKE_BITS)-1,
    LOWER = 1 << 17, MID = 185363, UPPER = 1 << 18
};

static uint64_t hit[3][ROWS][WORDS];
static int multiplier[ROWS], width[ROWS], lookup[STRIKE_MASK+1], ends[RELEASES+1];
#ifdef DUAL_SIGNS
static int sign_row[ROWS];
#endif
static unsigned char composite[UPPER+1];
static uint64_t phases, padded, checks, contacts[3];

static void init(void) {
    for (int i = 0; i <= STRIKE_MASK; ++i) lookup[i] = -1;
    for (int i = 0; i < ROWS; ++i) {
        assert(scanf("%d%d", &multiplier[i], &width[i]) == 2);
        assert(multiplier[i] >= -RADIUS && multiplier[i] <= RADIUS);
        assert(width[i] > 0 && width[i] <= LENGTH);
        int code = RADIUS+multiplier[i];
#ifdef DUAL_SIGNS
        assert(scanf("%d", &sign_row[i]) == 1 && (sign_row[i] == 1 || sign_row[i] == -1));
        code += (sign_row[i] == 1) << 9;
#endif
        assert(lookup[code] == -1);
        lookup[code] = i;
    }
    for (int i = 0; i < RELEASES; ++i) {
        assert(scanf("%d", &ends[i]) == 1);
        ends[i] *= BIN;
        assert(ends[i] > (i ? ends[i-1] : 0) && ends[i] < LENGTH);
    }
    ends[RELEASES] = LENGTH;
    for (int p = 2; p*p <= UPPER; ++p) {
        if (!composite[p]) {
            for (int j = p*p; j <= UPPER; j += p) composite[j] = 1;
        }
    }
}

// Half the shortest even period is the order of four.
static int period(int p) {
    int d = (p-1)/2, remaining = d;
    for (int q = 2; q*q <= remaining; ++q) {
        if (remaining%q) continue;
        while (remaining%q == 0) remaining /= q;
        while (d%q == 0 && power(4, d/q, p) == 1) d /= q;
    }
    if (remaining > 1 && power(4, d/remaining, p) == 1) d /= remaining;
    assert(power(4, d, p) == 1 && (p-1)%(2*d) == 0);
    return 2*d;
}

static void strike(int band, int row, int j, int step) {
    assert(row >= 0 && row < ROWS);
    for (; j < width[row]; j += step) {
        hit[band][row][j/64] |= UINT64_C(1) << (j%64);
        ++contacts[band];
    }
}

static void small(int p, int step) {
    int x = (int)power(2, FIRST, p);
    int inverse = (int)power((p+1)/2, 2*FIRST, p);
    for (int j = 0; j < step; ++j) {
        for (int t = -1; t <= 1; t += 2) {
            int residue = (RADIUS-(int64_t)x*x-inverse-t*x)%p;
            if (residue < 0) residue += p;
            for (int v = residue-RADIUS; v <= RADIUS; v += p) {
#ifdef DUAL_SIGNS
                int sign = (j & 1) ? -t : t;
                int row = lookup[RADIUS+v+((sign == 1) << 9)];
                if (row >= 0) strike(0, row, j, step);
#else
                int row = lookup[RADIUS+v];
                if (row >= 0 && (v+((j&1) ? -t : t))%3 == 0) strike(0, row, j, step);
#endif
            }
        }
        x = (2*x)%p;
        inverse = (inverse+(((-(inverse&3)*(p&3))&3)*p))/4;
    }
}

static void sieve(int ceiling) {
    assert(ceiling <= UPPER);
    int ordinal = 0;
    for (int p = 5; p <= ceiling; p += 2) {
        if (composite[p]) continue;
        int step = period(p);
        phases += step;
        if (p <= 256*RADIUS) {
            small(p, step);
            continue;
        }
        int length = (step+15)&~15;
        padded += length-step;
        Result out = {0};
        filtered(p, FIRST, length, &out, 0);
        if (ordinal++%257 == 0) {
            Result truth = {0};
            scalar(p, FIRST, length, &truth);
            assert(truth.count == out.count);
            assert(!memcmp(truth.hit, out.hit, out.count*sizeof(uint32_t)));
            ++checks;
        }
        int band = (p > LOWER)+(p > MID);
        for (int k = 0; k < out.count; ++k) {
            int j = out.hit[k] >> STRIKE_BITS;
            if (j < step) strike(band, lookup[out.hit[k]&STRIKE_MASK], j, step);
        }
    }
    printf("stats %" PRIu64 " %" PRIu64 " %" PRIu64 " %" PRIu64 " %" PRIu64 " %" PRIu64 "\n",
           phases, padded, checks, contacts[0], contacts[1], contacts[2]);
}

#ifndef DUAL_SIGNS
static void report(void) {
    int bins[LENGTH/BIN] = {0};
    for (int row = 0; row < ROWS; ++row) {
        for (int batch = 0; batch <= RELEASES; ++batch) {
            int tally[2][4] = {{0}};
            int start = batch ? ends[batch-1] : 0;
            for (int j = start; j < ends[batch] && j < width[row]; j += 64) {
                uint64_t live = ~hit[0][row][j/64];
                if (width[row]-j < 64) live &= UINT64_MAX >> (64-(width[row]-j));
                bins[j/BIN] += __builtin_popcountll(live);
                uint64_t a = hit[1][row][j/64], b = hit[2][row][j/64];
                uint64_t survivors[] = {live, live & ~a, live & ~b, live & ~(a|b)};
                for (int parity = 0; parity <= 1; ++parity) {
                    uint64_t mask = UINT64_C(0x5555555555555555) << parity;
                    for (int i = 0; i < 4; ++i) {
                        tally[parity][i] += __builtin_popcountll(survivors[i]&mask);
                    }
                }
            }
            for (int i = 0; i < 2; ++i) {
                int *r = tally[i];
                printf("cell %d %d %d %d %d %d %d\n", multiplier[row], batch, i,
                       r[0], r[1], r[2], r[3]);
            }
        }
    }
    printf("bins");
    for (int j = 0; j < LENGTH/BIN; ++j) printf(" %d", bins[j]);
    putchar('\n');
}
#endif

#ifndef QUARTICBATCH_LIBRARY
static void timing(uint64_t p, int ordinal) {
    int passes = p <= UPPER ? 1 : 3;
    int length = ends[RELEASES-1];
    for (int trial = 0; trial < passes; ++trial) {
        Result whole = {0}, simple = {0}, piece = {0};
        uint64_t start = now();
        scalar(p, FIRST, length, &simple);
        uint64_t reference = now()-start, single = 0, split[RELEASES];
        uint32_t combined[LIMIT];
        int kept = 0, total = 0;
#ifdef DENSE_PANEL
        int clipped = 0;
#endif
        for (int i = 0; i < 2; ++i) {
            if ((i+ordinal+trial)&1) {
                start = now();
                filtered(p, FIRST, length, &whole, 0);
                single = now()-start;
                continue;
            }
            int offset = 0;
            for (int j = 0; j < RELEASES; ++j) {
                start = now();
                piece.count = piece.kept = 0;
                filtered(p, FIRST+offset, ends[j]-offset, &piece, 0);
                assert(total+piece.count <= LIMIT);
                for (int k = 0; k < piece.count; ++k) {
                    uint32_t code = piece.hit[k]+((uint32_t)offset << STRIKE_BITS);
                    combined[total++] = code;
#ifdef DENSE_PANEL
                    int row = lookup[code & STRIKE_MASK];
                    assert(row >= 0);
                    clipped += (int)(code >> STRIKE_BITS) < width[row];
#endif
                }
                kept += piece.kept;
                split[j] = now()-start;
                offset = ends[j];
            }
        }
        assert(whole.count == simple.count && total == simple.count && kept == whole.kept);
        assert(!memcmp(whole.hit, simple.hit, total*sizeof(uint32_t)));
        assert(!memcmp(combined, simple.hit, total*sizeof(uint32_t)));
        printf("time %" PRIu64 " %d %d %d %" PRIu64 " %" PRIu64,
               p, trial, total, kept, reference, single);
        for (int j = 0; j < RELEASES; ++j) printf(" %" PRIu64, split[j]);
#ifdef DENSE_PANEL
        printf(" %d", clipped);
#endif
        putchar('\n');
    }
}

int main(void) {
    init();
    sieve(UPPER);
    report();
    uint64_t p;
    int i = 0;
    while (scanf("%" SCNu64, &p) == 1) timing(p, i++);
    return 0;
}
#endif

