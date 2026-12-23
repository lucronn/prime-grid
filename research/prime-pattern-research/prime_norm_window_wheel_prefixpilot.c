/* Shared-prefix inverse on supplied real verticals of miniature binary lines. */
#include <assert.h>
#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef uint64_t Word;
typedef int64_t Signed;
enum { PANELS = 108, HEIGHT = 23, VERTICALS = 2048, PASSES = 5 };
typedef struct { Word key; int panel; } Entry;
typedef struct {
    int low_bits, step_bits;
    Signed F, M, L;
    Word high[PANELS];
    Signed energy[VERTICALS];
} Band;
typedef struct { int rank; Word key; } Match;
typedef struct { unsigned counts[PANELS][HEIGHT]; } Output;

static Word random_word(Word *state) {
    Word z = (*state += UINT64_C(0x9e3779b97f4a7c15));
    z = (z ^ (z >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
    z = (z ^ (z >> 27)) * UINT64_C(0x94d049bb133111eb);
    return z ^ (z >> 31);
}

static Word cpu_ns(void) {
    struct timespec now;
    if (clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &now)) abort();
    return (Word)now.tv_sec*1000000000+now.tv_nsec;
}

static Word isqrt(Word n) {
    Word k = (Word)sqrt((double)n);
    while (k*k > n) --k;
    while ((k+1)*(k+1) <= n) ++k;
    return k;
}

/* Newton updates double precision for both the solution and reciprocal
   derivative. Unsigned arithmetic retains the low 64 bits at every step. */
static Signed inverse(Word target, int bits) {
    Word n = target, reciprocal = 1;
    for (int known = 1; known < bits; known *= 2) {
        n -= (n+2*n*n-target)*reciprocal;
        reciprocal *= 2-(1+4*n)*reciprocal;
    }
    Word modulus = UINT64_C(1)<<bits;
    n &= modulus-1;
    return n >= modulus/2 ? -(Signed)(modulus-n) : (Signed)n;
}

static Match unpack(const Band *b, Signed target, Signed n) {
    Signed diff = n+2*n*n-target;
    Signed quotient = diff/b->M;
    Signed radix = b->L/b->M;
    /* F<L and energies are nonnegative, so the only negative rank is -1. */
    int rank = quotient < 0 ? -1 : (int)(quotient/radix);
    return (Match){rank, (Word)(quotient-rank*radix)};
}

static int compare_entries(const void *a, const void *b) {
    Word x = ((const Entry *)a)->key, y = ((const Entry *)b)->key;
    return (x > y)-(x < y);
}

static void shared(const Band *b, int g, Output *out) {
    Entry sorted[PANELS];
    for (int j = 0; j < g; ++j) sorted[j] = (Entry){b->high[j], j};
    qsort(sorted, g, sizeof(*sorted), compare_entries);
    memset(out->counts, 0, g*sizeof(out->counts[0]));
    for (int i = 0; i < VERTICALS; ++i) {
        Signed target = b->F-b->energy[i];
        Signed n = inverse(target, b->low_bits);
        Match hit = unpack(b, target, n);
        if (hit.rank < 0 || hit.rank >= HEIGHT) continue;
        int lo = 0, hi = g;
        while (lo < hi) {
            int mid = (lo+hi)/2;
            if (sorted[mid].key < hit.key) lo = mid+1;
            else hi = mid;
        }
        while (lo < g && sorted[lo].key == hit.key)
            ++out->counts[sorted[lo++].panel][hit.rank];
    }
}

static void separate(const Band *b, int g, Output *out) {
    memset(out->counts, 0, g*sizeof(out->counts[0]));
    for (int j = 0; j < g; ++j) {
        Signed F = b->F+b->M*(Signed)b->high[j];
        for (int i = 0; i < VERTICALS; ++i) {
            Signed target = F-b->energy[i];
            Signed n = inverse(target, b->step_bits);
            if (n < -b->M/2 || n >= b->M/2) continue;
            Signed diff = n+2*n*n-target;
            if (diff >= 0 && diff < HEIGHT*b->L) ++out->counts[j][diff/b->L];
        }
    }
}

static Band supply(int r, int a, int s, Word seed) {
    Signed X = INT64_C(1)<<(2*r), D = INT64_C(1)<<a;
    Signed low = random_word(&seed) & ((UINT64_C(1)<<s)-1);
    Signed M = INT64_C(1)<<(a-2+s), L = X/64;
    Signed F = (X+1+D*(3+18*low)-17)/72;
    Band b = {.low_bits=a-2+s, .step_bits=2*r-6, .F=F, .M=M, .L=L};
    Word tmax = UINT64_C(1)<<(2*r-a-8-s);
    assert(L/M == 16*(Signed)tmax && F+M*(Signed)(tmax-1) < L);
    assert(M*M/2-M/2 > HEIGHT*L);
    for (int j = 0; j < PANELS; ++j) b.high[j] = random_word(&seed) & (tmax-1);
    /* Select genuine y, with Hensel bits independent of the timed Newton solve.
       Subsequent direct square checks verify the selected panels and ranks. */
    Word limit = isqrt(36*(F+(HEIGHT-1)*L)+4);
    int planted = 0, trials = 0;
    while (planted < 3) {
        assert(++trials < 500000);
        Word y = 18*(random_word(&seed) % (limit/18)) + ((trials&1) ? 2 : 16);
        Signed energy = (y*y-4)/36;
        Signed target = F-energy;
        Signed n = 0;
        for (Signed bit = 1; bit < M; bit *= 2)
            if ((n+2*n*n-target) & bit) n += bit;
        if (n >= M/2) n -= M;
        Match hit = unpack(&b, target, n);
        if (planted == 0 && hit.rank == 0 && n < 0 && hit.key < tmax)
            b.high[0] = b.high[1] = hit.key;
        else if (planted == 1 && hit.rank == HEIGHT-1 && n > 0 && hit.key < tmax)
            b.high[2] = hit.key;
        else if (planted != 2 || hit.rank >= 0) continue;
        b.energy[planted++] = energy;
    }
    /* A regular grid avoids duplicate background coordinates. */
    for (int i = 3; i < VERTICALS; ++i) {
        Word y = 18*((limit/18)*(i-3)/(VERTICALS-3))+2;
        Signed energy = (y*y-4)/36;
        for (int j = 0; j < 3; ++j)
            if (energy == b.energy[j]) {
                y += 14;
                energy = (y*y-4)/36;
            }
        b.energy[i] = energy;
    }
    printf("r %d a %d s %d trials %d common %" PRId64 " planted %" PRIu64 " %" PRIu64 "\n",
           r, a, s, trials, F, b.high[0], b.high[2]);
    return b;
}

static Output check(const Band *b, int g) {
    Output reference = {0};
    int negatives = 0, wrong = 0, repeated = 0, total = 0;
    for (int i = 0; i < VERTICALS; ++i) {
        Signed target = b->F-b->energy[i];
        Signed n = inverse(target, b->low_bits);
        assert((n+2*n*n-target)%b->M == 0);
        Match hit = unpack(b, target, n);
        Match unsigned_hit = unpack(b, target, n < 0 ? n+b->M : n);
        assert(hit.key < (Word)(b->L/b->M));
        negatives += hit.rank < 0;
        int copies = 0;
        for (int j = 0; j < g; ++j) {
            Signed first = b->F+b->M*(Signed)b->high[j];
            int found = -1;
            for (int rank = 0; rank < HEIGHT; ++rank) {
                Signed square = 17+72*(first+rank*b->L)-(72*b->energy[i]+8);
                if (square <= 0) continue;
                Word x = isqrt(square);
                if (x*x == (Word)square) {
                    assert(found == -1);
                    found = rank;
                    ++reference.counts[j][rank];
                    ++copies;
                }
            }
            int result = hit.key == b->high[j] && hit.rank < HEIGHT ? hit.rank : -1;
            assert(result == found);
            int bad = unsigned_hit.key == b->high[j] && unsigned_hit.rank < HEIGHT ? unsigned_hit.rank : -1;
            wrong += bad != found;
        }
        total += copies;
        if (copies) repeated += copies-1;
    }
    assert(negatives && repeated && wrong);
    assert(reference.counts[0][0] && reference.counts[1][0] && reference.counts[2][HEIGHT-1]);
    printf("g %d hits %d duplicate losses %d negative %d uncentered changes %d\n",
           g, total, repeated, negatives, wrong);
    return reference;
}

static int compare(const void *a, const void *b) {
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y)-(x < y);
}

static void run(const Band *b, int g) {
    Output reference = check(b, g), out;
    double us[3][PASSES];
    for (int pass = 0; pass < PASSES; ++pass) {
        for (int order = 0; order < 2; ++order) {
            int joint = order ^ (pass&1);
            Word start = cpu_ns();
            if (joint) shared(b, g, &out);
            else separate(b, g, &out);
            us[joint][pass] = (cpu_ns()-start)/1000.0;
            assert(memcmp(&out, &reference, g*sizeof(out.counts[0])) == 0);
        }
        us[2][pass] = us[0][pass]/us[1][pass];
    }
    printf("separate_us shared_us speedup");
    for (int i = 0; i < 3; ++i) {
        qsort(us[i], PASSES, sizeof(double), compare);
        printf(" %.3f/%.3f/%.3f", us[i][0], us[i][PASSES/2], us[i][PASSES-1]);
    }
    puts("");
}

int main(void) {
    Band small = supply(18, 11, 10, 2026122001);
    Band large = supply(27, 17, 15, 2026122002);
    run(&small, 16);
    run(&small, PANELS);
    run(&large, 16);
    run(&large, PANELS);
    return 0;
}
