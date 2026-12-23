/* Shared-slope update pilot. Inputs to the timed kernel are reduced residues. */
#include <assert.h>
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef uint64_t Word;
typedef __uint128_t Wide;

enum { EXPONENT = 173058884, MAX_G = 80, MAX_C = 8, BATCH = 512,
       WIDTH = 65536, SIEVE = 1 << 19, SLOTS = 1 << 23 };
static const Word ALL = UINT64_MAX, NONE = UINT64_MAX-1;

typedef struct {
    int g, count, length, stride;
    Wide d, high[MAX_G], low[MAX_G];
    Word top[MAX_C], bottom[MAX_C], quotient[MAX_G];
} Draw;

typedef struct {
    Word p, a, q, w, coeff[MAX_C];
} Row;

static Word random_word(Word *state) {
    Word z = (*state += UINT64_C(0x9e3779b97f4a7c15));
    z = (z ^ (z >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
    z = (z ^ (z >> 27)) * UINT64_C(0x94d049bb133111eb);
    return z ^ (z >> 31);
}

static Word multiply(Word a, Word b, Word p) {
    return (Wide)a*b % p;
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

static Wide wide_product(Wide a, Wide b, Wide n) {
    /* The primorial fits below 2^127, so doubling fits a Wide. */
    Wide z = 0;
    while (b) {
        if (b & 1) z = (z+a)%n;
        a = (a+a)%n;
        b >>= 1;
    }
    return z;
}

static unsigned char composite[SIEVE+1];

static void sieve(void) {
    for (int p = 2; p*p <= SIEVE; ++p)
        if (!composite[p])
            for (int n = p*p; n <= SIEVE; n += p) composite[n] = 1;
}

static void window(Word start, Word *primes) {
    unsigned char struck[WIDTH] = {0};
    Word stop = start+WIDTH;
    assert(stop <= (Word)SIEVE*SIEVE);
    for (Word p = 2; p*p < stop; ++p) {
        if (composite[p]) continue;
        for (Word n = ((start+p-1)/p)*p; n < stop; n += p)
            struck[n-start] = 1;
    }
    int used = 0;
    for (int i = 0; i < WIDTH && used < BATCH; ++i)
        if (!struck[i]) primes[used++] = start+i;
    assert(used == BATCH);
}

static Wide correction(int g) {
    Wide modulus = 1;
    for (int p = 2; p < g; ++p) {
        if (composite[p]) continue;
        assert(modulus < ((Wide)1<<127)/p);
        modulus *= p;
    }
    Wide value = 1, base = 2;
    for (int e = EXPONENT; e; e >>= 1) {
        if (e & 1) value = wide_product(value, base, modulus);
        base = wide_product(base, base, modulus);
    }
    Wide d = (value+modulus-1)%modulus;
    for (int p = 2; p < g; ++p)
        if (!composite[p]) assert((d+1)%p == power(2, EXPONENT, p));
    return d;
}

static Draw make_draw(int g, int count, Word *state) {
    Draw draw = {.g=g, .count=count, .length=SLOTS/g, .d=correction(g)};
    draw.stride = (draw.length+63)/64;
    for (int k = 0; k < count; ++k) {
        draw.top[k] = random_word(state);
        draw.bottom[k] = random_word(state);
        assert(draw.top[k] != UINT64_MAX);
    }
    for (int j = 0; j < g; ++j) {
        Word weight = 1, sum = 0;
        for (int k = 0; k < count; ++k) {
            draw.high[j] += (Wide)weight*draw.top[k];
            draw.low[j] += (Wide)weight*draw.bottom[k];
            sum += weight;
            weight *= j;
        }
        assert(sum < (UINT64_C(1)<<45));
        draw.quotient[j] = draw.high[j]>>64;
        assert(draw.quotient[j] == (draw.high[j]+sum)/UINT64_MAX);
    }
    return draw;
}

/* The reference expands the coefficient words before reducing the polynomial. */
static Word direct_v(const Draw *draw, int j, Word T, Word p) {
    Wide value = (Wide)(Word)draw->high[j]*T + draw->low[j];
    value += (Wide)draw->quotient[j]*(draw->d%p);
    return value%p;
}

static void force_hit(const Draw *draw, Row *row, int j, int i) {
    Word p = row->p, T = power(2, EXPONENT-64, p);
    Word v = direct_v(draw, j, T, p);
    Word pos = (v+(Wide)i*row->w)%p;
    row->a = (p-multiply(row->q, pos, p))%p;
}

static void prepare(const Draw *draw, const Word *primes, Row *rows, Word *state) {
    for (int h = 0; h < BATCH; ++h) {
        Row *row = rows+h;
        Word p = row->p = primes[h];
        Word T = power(2, EXPONENT-64, p);
        row->a = random_word(state)%p;
        row->q = 1+random_word(state)%(p-1);
        row->w = 1+random_word(state)%(p-1);
        for (int k = 0; k < draw->count; ++k)
            row->coeff[k] = ((Wide)draw->top[k]*T+draw->bottom[k])%p;
        if (h%8 == 0) {
            int j = (h/8)%draw->g;
            int i = h == 0 ? 0 : h == 8 ? draw->length-1 : (int)(random_word(state)%draw->length);
            force_hit(draw, row, j, i);
        }
    }
}

static void update(const Draw *draw, const Row *row, Word *mask, Word *roots) {
    Word p = row->p;
    Word U = (power(2, EXPONENT, p)+p-(Word)(draw->d%p))%p;
    Word step = multiply(row->q, row->w, p);
    Word reciprocal = step ? inverse(step, p) : 0;
    for (int j = 0; j < draw->g; ++j) {
        Wide polynomial = 0;
        for (int k = draw->count-1; k >= 0; --k)
            polynomial = polynomial*j+row->coeff[k];
        Word v = (polynomial+(Wide)draw->quotient[j]*(p-U))%p;
        Word start = (row->a+(Wide)row->q*v)%p;
        Word *panel = mask+j*draw->stride;
        Word root;
        if (step) {
            root = multiply(p-start, reciprocal, p);
            if (root < (Word)draw->length) panel[root/64] |= UINT64_C(1)<<(root%64);
        } else if (start) {
            root = NONE;
        } else {
            root = ALL;
            memset(panel, 255, draw->stride*sizeof(Word));
            int tail = draw->length%64;
            if (tail) panel[draw->stride-1] = (UINT64_C(1)<<tail)-1;
        }
        if (roots) roots[j] = root;
    }
}

static size_t words(const Draw *draw) {
    return (size_t)draw->stride*draw->g;
}

static int occupied(const Draw *draw, const Word *mask) {
    int count = 0;
    for (size_t i = 0; i < words(draw); ++i) count += __builtin_popcountll(mask[i]);
    return count;
}

static Word cpu_ns(void) {
    struct timespec t;
    if (clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &t) != 0) abort();
    return (Word)t.tv_sec*1000000000+t.tv_nsec;
}

static Word check_row(const Draw *draw, const Row *row, Word *actual, Word *expected,
                      int walk, int forced) {
    Word roots[MAX_G], p = row->p;
    Word T = power(2, EXPONENT-64, p);
    Word qinv = power(row->q, p-2, p), winv = power(row->w, p-2, p);
    Word target = multiply(p-row->a, qinv, p);
    Word changes = 0;
    update(draw, row, actual, roots);
    for (int j = 0; j < draw->g; ++j) {
        Word v = direct_v(draw, j, T, p);
        Word start = (row->a+multiply(row->q, v, p))%p;
        Word root = start ? NONE : ALL;
        if (row->q && row->w) root = multiply(target+p-v, winv, p);
        assert(root == roots[j]);
        if (j == forced) {
            assert(root < (Word)draw->length);
            Wide raw = 0;
            for (int k = draw->count-1; k >= 0; --k) raw = raw*j+row->coeff[k];
            changes += raw%p != v;
        }
        Word *panel = expected+j*draw->stride;
        if (root < (Word)draw->length) panel[root/64] |= UINT64_C(1)<<(root%64);
        if (root == ALL) {
            for (int i = 0; i < draw->length; ++i) panel[i/64] |= UINT64_C(1)<<(i%64);
        }
        if (j == walk) {
            Word pos = start, step = multiply(row->q, row->w, p);
            for (int i = 0; i < draw->length; ++i) {
                assert((pos == 0) == (root == ALL || root == (Word)i));
                pos += step;
                if (pos >= p) pos -= p;
            }
        }
    }
    return changes;
}

static void zero_controls(const Draw *draw, Row row, Word *mask, Word *expected) {
    size_t bytes = words(draw)*sizeof(Word);
    for (int mode = 0; mode < 3; ++mode) {
        memset(mask, 0, bytes);
        memset(expected, 0, bytes);
        if (mode == 0) {
            row.w = 0;
            force_hit(draw, &row, 1, 0);
        } else {
            row.w = 1;
            row.q = 0;
            row.a = mode-1;
        }
        check_row(draw, &row, mask, expected, 1, -1);
        assert(memcmp(mask, expected, bytes) == 0);
        int hits = occupied(draw, mask);
        if (mode == 0) assert(hits >= draw->length && hits < draw->length*draw->g);
        if (mode == 1) assert(hits == draw->length*draw->g);
        if (mode == 2) assert(hits == 0);
    }
}

static Word median(Word a, Word b, Word c) {
    if (a > b) return median(b, a, c);
    if (c < a) return a;
    return b < c ? b : c;
}

int main(void) {
    const int panels[] = {35, 50, 80};
    Word state = 20261220, primes[BATCH], checked = 0, changes = 0;
    Word *actual = malloc((SLOTS/64+MAX_G)*sizeof(Word));
    Word *expected = malloc((SLOTS/64+MAX_G)*sizeof(Word));
    Row rows[BATCH];
    assert(actual && expected);
    sieve();
    double minimum = 1e30, maximum = 0, worst = 0;
    int failed = 0;
    puts("bits high panels coefficients hits median_ns_per_prime median_ns_per_panel pass_ns_per_panel");
    for (int bits = 34; bits <= 38; bits += 2) {
        for (int high = 0; high < 2; ++high) {
            window(high ? (UINT64_C(1)<<bits)-WIDTH : UINT64_C(1)<<(bits-1), primes);
            printf("window %" PRIu64 " %" PRIu64 "\n", primes[0], primes[BATCH-1]);
            for (int index = 0; index < 3; ++index) {
                int g = panels[index];
                for (int count = 4; count <= 8; count += 2) {
                    Draw draw = make_draw(g, count, &state);
                    size_t bytes = words(&draw)*sizeof(Word);
                    prepare(&draw, primes, rows, &state);
                    memset(actual, 0, bytes);
                    memset(expected, 0, bytes);
                    for (int h = 0; h < BATCH; ++h) {
                        int forced = h%8 == 0 ? (h/8)%g : -1;
                        int walk = h == 0 || h == 8 ? forced : -1;
                        changes += check_row(&draw, rows+h, actual, expected, walk, forced);
                        checked += g;
                    }
                    assert(memcmp(actual, expected, bytes) == 0);
                    int hits = occupied(&draw, expected);
                    assert(hits > 0);
                    Word times[3];
                    for (int pass = 0; pass < 3; ++pass) {
                        Word start = cpu_ns();
                        memset(actual, 0, bytes);
                        for (int h = 0; h < BATCH; ++h) update(&draw, rows+h, actual, NULL);
                        int total = occupied(&draw, actual);
                        times[pass] = cpu_ns()-start;
                        assert(total == hits && memcmp(actual, expected, bytes) == 0);
                        double ns = (double)times[pass]/(BATCH*g);
                        if (ns > worst) worst = ns;
                        if (ns > 1000) ++failed;
                    }
                    double mid = (double)median(times[0], times[1], times[2])/BATCH;
                    if (mid/g < minimum) minimum = mid/g;
                    if (mid/g > maximum) maximum = mid/g;
                    printf("%d %d %d %d %d %.2f %.2f", bits, high, g, count, hits, mid, mid/g);
                    for (int pass = 0; pass < 3; ++pass)
                        printf(" %.2f", (double)times[pass]/(BATCH*g));
                    puts("");
                    if (!high && bits == 34 && count == 4)
                        zero_controls(&draw, rows[0], actual, expected);
                }
            }
        }
    }
    assert(changes > 0);
    printf("checked %" PRIu64 " changed_forced %" PRIu64 " medians_ns %.2f %.2f "
           "worst_pass_ns %.2f missed %d\n", checked, changes, minimum, maximum, worst, failed);
    free(expected);
    free(actual);
    return failed ? 1 : 0;
}
