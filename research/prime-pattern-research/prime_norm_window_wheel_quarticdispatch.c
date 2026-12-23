// Check ordered publication and time ordinal dispatch on four mock batches.
#define _POSIX_C_SOURCE 200809L
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

enum { JOBS = 4, PERIOD = 64, LAST = 3*PERIOD+1, ORDINALS = 1000000 };
static unsigned char route[JOBS][PERIOD];

static int share(const char *arg) {
    char *end;
    long n = strtol(arg, &end, 10);
    return end == arg || *end || n < 0 || n > PERIOD ? -1 : (int)n;
}

static void pair(int job, int start, int stop) {
    for (int i = start; i < stop; ++i) {
        route[job][i] = 2;
        route[job+1][i] = 0;
    }
}

// Every serial job would publish IDs job*n+1 through (job+1)*n.
// Keep work for the next release private until that release is complete.
static int replay(int n, int a, int b, int c) {
    int pending[JOBS][LAST] = {{0}};
    int visible = 0;
    for (int pass = 0; pass < JOBS; ++pass) {
        for (int i = 0; i < n; ++i) {
            int width = route[pass][i%PERIOD];
            if (pass+width > JOBS || (width == 0) != (pending[pass][i] != 0))
                return 0;
            for (int job = pass; job < pass+width; ++job) {
                if (pending[job][i]) return 0;
                pending[job][i] = job*n+i+1;
            }
        }
        for (int i = 0; i < n; ++i) {
            if (pending[pass][i] != ++visible) return 0;
            if (pass+1 < JOBS) {
                int ordinal = i%PERIOD;
                int early = pass == 0 ? ordinal < a :
                            pass == 1 ? ordinal >= PERIOD-b : ordinal < c;
                int expected = early ? (pass+1)*n+i+1 : 0;
                if (pending[pass+1][i] != expected) return 0;
            }
        }
    }
    return visible == JOBS*n;
}

static uint64_t wall_ns(void) {
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC, &t)) exit(1);
    return (uint64_t)t.tv_sec*1000000000 + t.tv_nsec;
}

static double benchmark(void) {
    uint64_t longest = 0;
    const uint64_t count = JOBS*ORDINALS;
    for (int trial = 0; trial < 3; ++trial) {
        uint64_t checksum = 0;
        for (int pass = 0; pass < JOBS; ++pass) {
            // Force one lookup even for ordinals that have no work this pass.
            const volatile unsigned char *row = route[pass];
            uint64_t start = wall_ns();
            for (int i = 0; i < ORDINALS; ++i) {
                int width = row[i%PERIOD];
                if (!width) continue;
                int id = pass*ORDINALS+i+1;
                checksum += id;
                if (width == 2) checksum += id+ORDINALS;
            }
            uint64_t elapsed = wall_ns()-start;
            if (elapsed > longest) longest = elapsed;
        }
        if (checksum != count*(count+1)/2) exit(1);
    }
    return (double)longest/ORDINALS;
}

#ifdef COALESCE_TIMING
#define DUAL_SIGNS
#define QUARTICSTRIP_LIBRARY
#define DUAL_HIT_LIMIT (2*17*4096)
#include "prime_norm_window_wheel_quarticstrip.c"

// Compare passes 2 to 6. A prime above the reserved region starts at
// pass 3. A lower prime is handled by a joint 2+3 scan and three singles.
static const int cuts[] = {1, 2, 4, 7, 11, 18};
static Result piece;
typedef struct {
    uint64_t prime;
    int hits;
    uint32_t *expected;
} Sample;

static void prepare(Sample *s, int start) {
    if (scanf("%" SCNu64, &s->prime) != 1) exit(1);
    piece.count = 0;
    scalar(s->prime, FIRST+4096*cuts[start], 4096*(18-cuts[start]), &piece);
    s->hits = piece.count;
    s->expected = calloc(s->hits+1, sizeof(uint32_t));
    if (!s->expected) exit(1);
    memcpy(s->expected, piece.hit, s->hits*sizeof(uint32_t));
}

static uint64_t visit(const Sample samples[PERIOD], int start, int shift, int shared) {
    int seen[PERIOD] = {0};
    uint64_t begin = now();
    for (int pass = start; pass < 5; ++pass) {
        for (int i = 0; i < PERIOD; ++i) {
            int width = 1;
            if (shared) {
                if (start) width = route[pass-1][i];
                else if (pass < 2) width = pass == 0 ? 2 : 0;
            }
            if (!width) continue;
            const Sample *s = &samples[(i+shift)%PERIOD];
            int length = 4096*(cuts[pass+width]-cuts[pass]);
            piece.count = piece.kept = 0;
            filtered(s->prime, FIRST+4096*cuts[pass], length, &piece, 0);
            uint32_t offset = (uint32_t)(4096*(cuts[pass]-cuts[start])) << STRIKE_BITS;
            assert(seen[i]+piece.count <= s->hits);
            for (int j = 0; j < piece.count; ++j)
                assert(s->expected[seen[i]+j] == offset+piece.hit[j]);
            seen[i] += piece.count;
        }
    }
    uint64_t elapsed = now()-begin;
    for (int i = 0; i < PERIOD; ++i)
        assert(seen[i] == samples[(i+shift)%PERIOD].hits);
    return elapsed;
}

#ifdef COALESCE_LONG
enum { BLOCKS = 4, REPEATS = 2 };
#else
enum { BLOCKS = 1, REPEATS = 1 };
#endif

static uint64_t total(const Sample *samples, int start, int round, int shared) {
    uint64_t elapsed = 0;
    for (int repeat = 0; repeat < REPEATS; ++repeat)
        for (int block = 0; block < BLOCKS; ++block)
            elapsed += visit(samples+block*PERIOD, start, 13*round+31*repeat, shared);
    return elapsed;
}

static void compare(void) {
    int panel, depth;
    while (scanf("%d %d", &panel, &depth) == 2) {
        assert((depth == 56 || depth == 60) && 0 <= panel && panel <= 2);
        int start = depth == 60;
        Sample samples[BLOCKS*PERIOD];
        int hits = 0;
        for (int i = 0; i < BLOCKS*PERIOD; ++i) {
            prepare(samples+i, start);
            hits += samples[i].hits;
        }
        if (panel == 0) assert(hits > 0);
        for (int round = 0; round < (panel ? 16 : 1); ++round) {
            int first = ((round%4 == 1 || round%4 == 2) != (panel == 2));
            uint64_t elapsed[2];
            elapsed[first] = total(samples, start, round, first);
            elapsed[1-first] = total(samples, start, round, 1-first);
            printf("paired %d %d %d %d %d %" PRIu64 " %" PRIu64 "\n",
                   panel, depth, round, first, hits, elapsed[0], elapsed[1]);
        }
        for (int i = 0; i < BLOCKS*PERIOD; ++i) free(samples[i].expected);
    }
}
#endif

int main(int argc, char **argv) {
    if (argc != 4) return 1;
    int a = share(argv[1]), b = share(argv[2]), c = share(argv[3]);
    if (a < 0 || b < 0 || c < 0 || a+b > PERIOD || b+c > PERIOD) return 1;
    memset(route, 1, sizeof(route));
    pair(0, 0, a);
    pair(1, PERIOD-b, PERIOD);
    pair(2, 0, c);
    for (int n = 0; n <= LAST; ++n) {
        if (!replay(n, a, b, c)) return 1;
    }
    printf("dispatch %d %d %d %d %.6f\n", a, b, c, LAST+1, benchmark());
#ifdef COALESCE_TIMING
    compare();
#endif
    return 0;
}
