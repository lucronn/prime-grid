/* Exact positive norm counts and complete-class parity reads on small panels. */
#include <assert.h>
#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

enum {
    LENGTH = 1021, STRIDE = 24576, COORDS = 7200, BLOCKS = 4,
    PASSES = 5, MAX_READS = 176, TABLE_BITS = 1 << 25
};
enum Method { WALK, BITMAP, STREAM, SEPARATE, METHODS };
typedef struct { int first, step, length; } Panel;
typedef struct {
    int rank, reads, visits;
    unsigned char bits[MAX_READS];
} Trace;
static uint64_t bits[TABLE_BITS/64];
static int head[STRIDE], previous[COORDS];
static volatile uint64_t digest;

static uint64_t cpu_ns(void) {
    struct timespec t;
    if (clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &t) != 0) abort();
    return (uint64_t)t.tv_sec*1000000000+t.tv_nsec;
}

static int last(Panel p) {
    return p.first+(p.length-1)*p.step;
}

/* The direct and bitmap controls follow the earlier Cantor pilot.
   Positive x must be 3 mod 6, positive y must be 2 or -2 mod 18. */
static int walk(int n) {
    int label = 17+72*n, count = 0;
    int x = (int)sqrt((double)label);
    x -= (x-3)%6;
    for (int y = 2; 2*y*y < label; y += y%18 == 2 ? 14 : 4) {
        int target = label-2*y*y;
        while (x*x > target) x -= 6;
        count += x*x == target;
    }
    return count;
}

static void clear_table(int width) {
    assert(width > 0 && width <= TABLE_BITS);
    memset(bits, 0, (width+63)/64*sizeof(*bits));
}

static int bit(int i) {
    return (bits[i/64] >> (i%64)) & 1;
}

static void toggle(int i) {
    bits[i/64] ^= UINT64_C(1) << (i%64);
}

static void bitmap(Panel p, int *counts) {
    int top = last(p);
    clear_table(top+1);
    for (int i = 0, gap = 1; i <= top; i += gap++) toggle(i);
    for (int i = 0; i < p.length; ++i) {
        int n = p.first+i*p.step, count = 0;
        for (int y = 2; 2*y*y <= 72*n+8; y += y%18 == 2 ? 14 : 4)
            count += bit(n-(2*y*y-8)/72);
        counts[i] = count;
    }
}

static int last_y(int top) {
    int bound = (int)sqrt(36.0*top+4);
    int y = bound-bound%18;
    if (bound%18 >= 16) return y+16;
    if (bound%18 >= 2) return y+2;
    return y-2;
}

static int sweep(Panel p) {
    int parity = 0;
    if (p.length <= 4) {
        for (int i = 0; i < p.length; ++i) parity ^= walk(p.first+i*p.step);
        return parity & 1;
    }
    clear_table(p.step);
    int top = last(p), left = 0, right = 0, left_gap = 1, right_gap = 1;
    for (int y = last_y(top); y > 0; y -= y%18 == 2 ? 4 : 14) {
        int shift = (2*y*y-8)/72;
        while (right <= top-shift) {
            toggle(right%p.step);
            right += right_gap++;
        }
        while (left < p.first-shift) {
            toggle(left%p.step);
            left += left_gap++;
        }
        parity ^= bit((top-shift)%p.step);
    }
    return parity;
}

/* Insert once at the upper edge. The first stale index ends the entire
   scan of that residue, so there is no need to delete expired entries. */
static void stream(Panel p, int *counts, int newest_only) {
    memset(counts, 0, p.length*sizeof(*counts));
    memset(head, -1, p.step*sizeof(*head));
    int top = last(p), next = 0, j = 0;
    for (int y = last_y(top); y > 0; y -= y%18 == 2 ? 4 : 14) {
        int shift = (2*y*y-8)/72, upper = top-shift;
        while (next <= upper) {
            int residue = next%p.step;
            previous[j] = head[residue];
            head[residue] = j;
            next += ++j;
        }
        for (int t = head[upper%p.step]; t >= 0; t = previous[t]) {
            int triangle = t*(t+1)/2;
            if (triangle < p.first-shift) break;
            int rank = p.length-1-(upper-triangle)/p.step;
            ++counts[rank];
            if (newest_only) break;
        }
    }
}

static int size(Panel p, int u, int d) {
    return 1+(p.length-1-u)/d;
}

static int query(Panel p, const int *counts, int u, int d, Trace *trace) {
    int n = size(p, u, d), parity = 0;
    if (counts) {
        for (int i = u; i < p.length; i += d) parity ^= counts[i];
        parity &= 1;
    } else {
        Panel sub = {p.first+p.step*u, p.step*d, n};
        parity = sweep(sub);
    }
    assert(trace->reads < MAX_READS);
    trace->visits += n;
    trace->bits[trace->reads++] = (unsigned char)parity;
    return parity;
}

static Trace read_classes(Panel p, int m, const int *counts, int final) {
    Trace trace = {.rank = -1};
    int found = -1, step = m;
    for (int u = 0; u < m-final; ++u) {
        if (query(p, counts, u, m, &trace) && found < 0) {
            found = u;
            if (final) break;
        }
    }
    if (final && found < 0) {
        int u = m-1;
        while (size(p, u, step) > 1) {
            int small = u+step;
            step *= 2;
            if (query(p, counts, small, step, &trace)) {
                found = small;
                break;
            }
        }
        if (found < 0 && query(p, counts, u, step, &trace)) found = u;
    }
    if (found < 0) return trace;
    while (size(p, found, step) > 1) {
        int small = found+step;
        step *= 2;
        if (query(p, counts, small, step, &trace)) found = small;
    }
    trace.rank = found;
    return trace;
}

static Trace evaluate(Panel p, int m, int final, enum Method mode, int *counts) {
    switch (mode) {
        case WALK:
            for (int i = 0; i < p.length; ++i) counts[i] = walk(p.first+i*p.step);
            break;
        case BITMAP:
            bitmap(p, counts);
            break;
        case STREAM:
            stream(p, counts, 0);
            break;
        case SEPARATE:
            return read_classes(p, m, NULL, final);
        default:
            abort();
    }
    return read_classes(p, m, counts, final);
}

static int compare(const void *a, const void *b) {
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y)-(x < y);
}

static void run(Panel *panels, int m, int final) {
    int reference[BLOCKS][LENGTH], counts[BLOCKS][LENGTH];
    Trace expected[BLOCKS], observed[BLOCKS];
    int hits = 0, odd = 0, multiple = 0, stale = 0, visits = 0, calls = 0, found = 0;
    int length = panels[0].length;
    for (int k = 0; k < BLOCKS; ++k) {
        Panel p = panels[k];
        assert(p.step <= STRIDE && last(p) < COORDS*(COORDS+1)/2);
        assert(72LL*last(p)+10000000 < INT32_MAX);
        expected[k] = evaluate(p, m, final, WALK, reference[k]);
        stream(p, counts[k], 1);
        for (int i = 0; i < length; ++i) {
            int value = reference[k][i];
            hits += value;
            odd += value & 1;
            multiple += value > 1;
            stale += value != counts[k][i];
        }
        visits += expected[k].visits;
        calls += expected[k].reads;
        found += expected[k].rank >= 0;
        if (expected[k].rank >= 0) assert(reference[k][expected[k].rank] & 1);
        if (final) assert(expected[k].visits <= length);
    }
    printf("f %d L %d H %d m %d final %d hits %d odd %d multi %d wrong %d "
           "calls %d visits %d found %d\n", panels[0].first, panels[0].step, length, m, final,
           hits, odd, multiple, stale, calls, visits, found);
    double us[METHODS][PASSES], ratio[METHODS][PASSES];
    for (int pass = 0; pass < PASSES; ++pass) {
        for (int order = 0; order < METHODS; ++order) {
            enum Method mode = (order+pass+final)%METHODS;
            uint64_t start = cpu_ns();
            for (int k = 0; k < BLOCKS; ++k)
                observed[k] = evaluate(panels[k], m, final, mode, counts[k]);
            us[mode][pass] = (cpu_ns()-start)/(1000.0*BLOCKS);
            for (int k = 0; k < BLOCKS; ++k) {
                Trace a = observed[k], b = expected[k];
                assert(a.rank == b.rank && a.reads == b.reads && a.visits == b.visits);
                assert(memcmp(a.bits, b.bits, b.reads) == 0);
                if (mode != SEPARATE)
                    assert(memcmp(counts[k], reference[k], length*sizeof(int)) == 0);
                digest += a.rank+a.reads+a.visits;
            }
        }
        for (int mode = 0; mode < METHODS; ++mode)
            ratio[mode][pass] = us[mode][pass]/us[STREAM][pass];
    }
    printf("us");
    for (int mode = 0; mode < METHODS; ++mode) {
        qsort(us[mode], PASSES, sizeof(double), compare);
        printf(" %.3f", us[mode][PASSES/2]);
    }
    printf(" paired");
    for (int mode = 0; mode < METHODS; ++mode) {
        if (mode == STREAM) continue;
        qsort(ratio[mode], PASSES, sizeof(double), compare);
        printf(" %.3f/%.3f/%.3f", ratio[mode][0], ratio[mode][PASSES/2], ratio[mode][PASSES-1]);
    }
    puts("");
}

int main(void) {
    const int base[] = {1<<18, 1<<21, 6144, 12288};
    const int steps[] = {32, 96, 12288, 24576};
    for (int group = 0; group < 4; ++group) {
        for (int large = 0; large < 2; ++large) {
            Panel panels[BLOCKS];
            for (int k = 0; k < BLOCKS; ++k) {
                int id = 8*group+4*large+k;
                panels[k] = (Panel){base[group]+id, steps[group], large ? LENGTH : 251};
            }
            for (int final = 0; final <= 1; ++final) {
                run(panels, 31, final);
                if (group >= 2 && large) run(panels, 163, final);
            }
        }
    }
    printf("digest %" PRIu64 "\n", digest);
    return 0;
}
