/* Supplied-residue benchmark for rounded panel starts and slopes. */
#include <assert.h>
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef uint64_t Word;
typedef __uint128_t Wide;

enum {
    PANELS = 16, LENGTH = 524288, STRIDE = LENGTH/64, WORDS = PANELS*STRIDE,
    BATCH = 2048, WIDTH = 1 << 17, SIEVE = 1 << 18, PASSES = 7,
    T_EXP = 173058716, R_EXP = T_EXP+88
};
static const Word ALL = UINT64_MAX, NONE = UINT64_MAX-1;

typedef struct { Word h, u, e; } Axis;
typedef struct { Word q; Axis a, b; } Panel;
typedef struct { Word p, A, Q, v, t, T; } Row;
typedef struct { Word a, b; } Offsets;
typedef struct { Word a, b, root; } Trace;

/* Arithmetic and segmented sieve follow prime_norm_window_wheel_rootpilot.c. */
static Word random_word(Word *state) {
    Word z = (*state += UINT64_C(0x9e3779b97f4a7c15));
    z = (z ^ (z >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
    z = (z ^ (z >> 27)) * UINT64_C(0x94d049bb133111eb);
    return z ^ (z >> 31);
}

static Word uniform(Word *state, Word n) {
    Word r;
    do r = random_word(state); while (r < (-n)%n);
    return r%n;
}

static Word multiply(Word a, Word b, Word p) {
    return (Wide)a*b%p;
}

static Word power(Word a, Word e, Word p) {
    Word value = 1;
    while (e) {
        if (e & 1) value = multiply(value, a, p);
        a = multiply(a, a, p);
        e >>= 1;
    }
    return value;
}

static Word inverse(Word a, Word p) {
    Word r = p, s = a;
    __int128 x = 0, y = 1;
    while (s) {
        Word q = r/s;
        Word next = r-q*s;
        __int128 z = x-q*y;
        r = s;
        s = next;
        x = y;
        y = z;
    }
    assert(r == 1);
    return x < 0 ? x+p : x;
}

/* Deterministic strong probable-prime bases for odd q in the upper half
   of the unsigned 64-bit interval. */
static int prime_denominator(Word q) {
    const Word bases[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
    int s = __builtin_ctzll(q-1);
    for (size_t i = 0; i < sizeof(bases)/sizeof(bases[0]); ++i) {
        Word x = power(bases[i], (q-1)>>s, q);
        if (x == 1) continue;
        for (int k = 1; k < s && x != q-1; ++k) x = multiply(x, x, q);
        if (x != q-1) return 0;
    }
    return 1;
}

static Axis draw_axis(Word *state, Word q, int exponent) {
    Word x = uniform(state, q/2), y = uniform(state, q/2+1);
    Word h = 1+x+y, u = uniform(state, q);
    Word e = ((Wide)h*power(2, exponent, q)+u)%q;
    return (Axis){h, u, e};
}

static void draw(Word *state, Panel *panel) {
    for (int j = 0; j < PANELS; ++j) {
        Word q;
        do q = random_word(state) | (UINT64_C(1)<<63) | 1; while (!prime_denominator(q));
        panel[j].q = q;
        panel[j].a = draw_axis(state, q, R_EXP);
        panel[j].b = draw_axis(state, q, T_EXP);
    }
}

static unsigned char composite[SIEVE+1];

static void sieve(void) {
    for (int p = 2; p*p <= SIEVE; ++p)
        if (!composite[p])
            for (int n = p*p; n <= SIEVE; n += p) composite[n] = 1;
}

static void window(Word start, Row *rows, Word *state) {
    unsigned char struck[WIDTH] = {0};
    Word stop = start+WIDTH;
    assert(stop <= (Word)SIEVE*SIEVE);
    for (Word p = 2; p*p < stop; ++p) {
        if (composite[p]) continue;
        for (Word n = ((start+p-1)/p)*p; n < stop; n += p)
            struck[n-start] = 1;
    }
    int used = 0;
    for (int i = 0; i < WIDTH && used < BATCH; ++i) {
        if (struck[i]) continue;
        Word p = start+i;
        Row *r = rows+used++;
        r->p = p;
        r->A = uniform(state, p);
        r->Q = 1+uniform(state, p-1);
        r->v = uniform(state, p);
        r->t = uniform(state, p);
        r->T = power(2, T_EXP, p);
    }
    assert(used == BATCH);
}

static Word offset(Axis axis, Word width, Word reciprocal, Word p) {
    Word numerator = ((Wide)axis.h*width+axis.u+p-axis.e%p)%p;
    return (1+multiply(numerator, reciprocal, p))%p;
}

static void update(const Row *r, const Panel *panel, int two, Word *mask, Trace *trace) {
    Word p = r->p, R = ((Wide)r->T<<88)%p;
    Word start0 = (r->A+(Wide)r->Q*r->v)%p;
    Word slope0 = multiply(r->Q, 1+2*r->t, p);
    Word shared = !two && slope0 ? inverse(slope0, p) : 0;
    for (int j = 0; j < PANELS; ++j) {
        Word reciprocal = inverse(panel[j].q%p, p);
        Word a = offset(panel[j].a, R, reciprocal, p);
        Word b = two ? offset(panel[j].b, r->T, reciprocal, p) : 0;
        Word start = (start0+(Wide)r->Q*a)%p;
        Word slope = two ? (slope0+(Wide)2*r->Q*b)%p : slope0;
        Word *bits = mask+j*STRIDE;
        Word root;
        if (slope) {
            root = multiply(p-start, two ? inverse(slope, p) : shared, p);
            if (root < LENGTH) bits[root/64] |= UINT64_C(1)<<(root%64);
        } else if (start) {
            root = NONE;
        } else {
            root = ALL;
            memset(bits, 255, STRIDE*sizeof(Word));
        }
        if (trace) trace[j] = (Trace){a, b, root};
    }
}

/* Recover the numerator modulo pq by lifting from p, then divide by q
   directly. This never uses q^-1 mod p or the stored rounding remainder. */
static Word quotient(Axis axis, Word Wp, Word Wq, Word p, Word q, Word pinv) {
    Word x = ((Wide)axis.h*Wp+axis.u)%p;
    Word z = ((Wide)axis.h*Wq+axis.u)%q;
    Word gap = z >= x ? z-x : q-(x-z);
    Wide remainder = x+(Wide)p*multiply(gap, pinv, q);
    assert(remainder%q == z);
    return (1+remainder/q)%p;
}

static void reference(const Row *r, const Panel *panel, const Offsets *widths, Offsets *out) {
    Word p = r->p;
    Word R = power(4, R_EXP/2, p), T = power(4, T_EXP/2, p);
    for (int j = 0; j < PANELS; ++j) {
        Word q = panel[j].q, pinv = power(p, q-2, q);
        out[j].a = quotient(panel[j].a, R, widths[j].a, p, q, pinv);
        out[j].b = quotient(panel[j].b, T, widths[j].b, p, q, pinv);
    }
}

static void plant(Row *r, Offsets offsets, int two, Word rank) {
    Word slope = 1+2*(r->t+(two ? offsets.b : 0));
    Word y = (r->v+offsets.a+rank*slope)%r->p;
    r->A = (r->p-multiply(r->Q, y, r->p))%r->p;
}

static Word check(const Row *r, const Panel *panel, const Offsets *ref, int two,
                  Word *mask, Word *expected, int selected, int walk) {
    Trace trace[PANELS];
    update(r, panel, two, mask, trace);
    Word p = r->p;
    for (int j = 0; j < PANELS; ++j) {
        Word b = two ? ref[j].b : 0;
        assert(trace[j].a == ref[j].a && trace[j].b == b);
        Word start = (r->A+(Wide)r->Q*(r->v+ref[j].a))%p;
        Word slope = multiply(r->Q, 1+2*(r->t+b), p);
        Word root = start ? NONE : ALL;
        if (slope) root = multiply(p-start, power(slope, p-2, p), p);
        assert(root == trace[j].root);
        Word *bits = expected+j*STRIDE;
        if (root < LENGTH) bits[root/64] |= UINT64_C(1)<<(root%64);
        if (root == ALL) {
            for (int i = 0; i < LENGTH; ++i) bits[i/64] |= UINT64_C(1)<<(i%64);
        }
        if (walk && j == selected) {
            Word value = start;
            for (int i = 0; i < LENGTH; ++i) {
                assert((value == 0) == (root == ALL || root == (Word)i));
                value += slope;
                if (value >= p) value -= p;
            }
        }
    }
    return trace[selected].root;
}

static void zero_checks(Row base, const Panel *panel, const Offsets *ref,
                        Word *mask, Word *expected) {
    Word p = base.p;
    assert(ref[0].b);
    for (int mode = 0; mode < 3; ++mode) {
        Row r = base;
        if (mode == 2) r.Q = 0;
        r.t = (p/2+p-(mode == 1 ? ref[0].b : 0))%p;
        plant(&r, ref[0], 0, 0);
        for (int miss = 0; miss < 2; ++miss) {
            r.A = (r.A+miss)%p;
            for (int two = 0; two < 2; ++two) {
                memset(mask, 0, WORDS*sizeof(Word));
                memset(expected, 0, WORDS*sizeof(Word));
                Word root = check(&r, panel, ref, two, mask, expected, 0, 1);
                assert(memcmp(mask, expected, WORDS*sizeof(Word)) == 0);
                if (mode == 2 || mode == two) assert(root == (miss ? NONE : ALL));
                else assert(root < p && (miss || root == 0));
            }
        }
    }
}

static int occupied(const Word *mask) {
    int count = 0;
    for (int i = 0; i < WORDS; ++i) count += __builtin_popcountll(mask[i]);
    return count;
}

static Word cpu_ns(void) {
    struct timespec t;
    if (clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &t) != 0) abort();
    return (Word)t.tv_sec*1000000000+t.tv_nsec;
}

static int compare(const void *a, const void *b) {
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y)-(x < y);
}

static void run(Word start, Word state) {
    Row rows[BATCH];
    Panel panel[PANELS];
    Offsets widths[PANELS], ref[PANELS];
    Word *mask = calloc(WORDS, sizeof(Word));
    Word *expected[2] = {calloc(WORDS, sizeof(Word)), calloc(WORDS, sizeof(Word))};
    assert(mask && expected[0] && expected[1]);
    draw(&state, panel);
    window(start, rows, &state);
    for (int j = 0; j < PANELS; ++j) {
        widths[j].a = power(4, R_EXP/2, panel[j].q);
        widths[j].b = power(4, T_EXP/2, panel[j].q);
    }
    printf("window %" PRIu64 " %" PRIu64 "\n", rows[0].p, rows[BATCH-1].p);
    reference(rows, panel, widths, ref);
    zero_checks(rows[0], panel, ref, mask, expected[0]);
    memset(expected[0], 0, WORDS*sizeof(Word));
    int wrong[4] = {0};
    Word *checked[2] = {calloc(WORDS, sizeof(Word)), calloc(WORDS, sizeof(Word))};
    assert(checked[0] && checked[1]);
    for (int k = 0; k < BATCH; ++k) {
        Row *r = rows+k;
        reference(r, panel, widths, ref);
        int j = (k/16)%PANELS, method = (k/8)%2;
        Word rank = k < 16 ? 0 : LENGTH-1;
        if (k%8 == 0) {
            if (k >= 32) rank = uniform(&state, LENGTH);
            plant(r, ref[j], method, rank);
            Word p = r->p, reciprocal = inverse(panel[j].q%p, p);
            Word R = power(2, R_EXP, p);
            Axis truncated = panel[j].a;
            truncated.e = 0;
            wrong[0] += (ref[j].a+p-1)%p != ref[j].a;
            wrong[1] += offset(panel[j].a, r->T, reciprocal, p) != ref[j].a;
            wrong[2] += offset(truncated, R, reciprocal, p) != ref[j].a;
            if (method && rank) {
                Word y = r->v+ref[j].a+rank*(1+2*r->t+ref[j].b);
                wrong[3] += (r->A+(Wide)r->Q*y)%p != 0;
            }
        }
        for (int two = 0; two < 2; ++two) {
            int forced = k%8 == 0 && method == two;
            Word root = check(r, panel, ref, two, checked[two], expected[two], j, forced && k < 32);
            if (forced) assert(root == rank);
        }
    }
    printf("wrong terms changed %d %d %d %d\n", wrong[0], wrong[1], wrong[2], wrong[3]);
    for (int i = 0; i < 4; ++i) assert(wrong[i]);
    int hits[2];
    for (int two = 0; two < 2; ++two) {
        assert(memcmp(checked[two], expected[two], WORDS*sizeof(Word)) == 0);
        free(checked[two]);
        hits[two] = occupied(expected[two]);
    }
    printf("occupied %d %d\nsingle_ns dual_ns incremental_ns\n", hits[0], hits[1]);
    double ns[3][PASSES];
    for (int pass = 0; pass < PASSES; ++pass) {
        for (int order = 0; order < 2; ++order) {
            int two = order ^ (pass & 1);
            Word begin = cpu_ns();
            memset(mask, 0, WORDS*sizeof(Word));
            for (int k = 0; k < BATCH; ++k) update(rows+k, panel, two, mask, NULL);
            int total = occupied(mask);
            ns[two][pass] = (double)(cpu_ns()-begin)/(BATCH*PANELS);
            assert(hits[two] == total);
            assert(memcmp(mask, expected[two], WORDS*sizeof(Word)) == 0);
        }
        ns[2][pass] = ns[1][pass]-ns[0][pass];
        printf("%.3f %.3f %.3f\n", ns[0][pass], ns[1][pass], ns[2][pass]);
    }
    for (int i = 0; i < 3; ++i) {
        qsort(ns[i], PASSES, sizeof(double), compare);
        printf("min median max %.3f %.3f %.3f\n", ns[i][0], ns[i][PASSES/2], ns[i][PASSES-1]);
    }
    free(mask);
    free(expected[0]);
    free(expected[1]);
}

int main(void) {
    sieve();
    run((UINT64_C(1)<<35)+(1<<20), 2026122001);
    run((UINT64_C(1)<<36)-(1<<20), 2026122002);
    return 0;
}
