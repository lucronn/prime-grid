/* Shared signed sieve for two compact reciprocal prime panels. */
#include <assert.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

enum { START = 166096404, WIDTH = 1 << 22, BAND = 4096, BINS = WIDTH/BAND,
       LANES = 53, TOP = 315, LAST = 1 << 17 };

typedef struct {
    int width[2];
    uint64_t *struck;
} Row;

typedef struct {
    int u, phase;
} Hit;

static Row rows[2][LANES];
static unsigned char composite[LAST+1];
static uint64_t phase_count, contacts;
static int prime_count;

static Row *row(int u) {
    int a = abs(u);
    assert(a <= TOP && a%6 == 3);
    return &rows[u < 0][a/6];
}

static void clear_class(int u, int period, int residue) {
    Row *line = row(u);
    int first = (residue+period-START%period)%period;
    for (int i = first; i < line->width[1]; i += period)
        line->struck[i/64] |= UINT64_C(1) << (i%64);
}

static int square(int x) {
    for (int j = 1; j*j <= x; ++j)
        if (j*j == x) return 1;
    return 0;
}

static void prepare(void) {
    for (int i = 0; i < LANES; ++i) {
        int short_width, long_width;
        if (scanf("%d%d", &short_width, &long_width) != 2) abort();
        assert(0 <= short_width && short_width <= long_width && long_width <= WIDTH);
        for (int sign = 0; sign < 2; ++sign) {
            Row *line = &rows[sign][i];
            line->width[0] = short_width;
            line->width[1] = long_width;
            line->struck = calloc((long_width+63)/64+1, sizeof(uint64_t));
            if (!line->struck) abort();
        }
        int a = 3+6*i;
        if (a == 123) {
            clear_class(a, 5, 0);
            clear_class(-a, 5, 0);
        }
        if (square(a-2)) clear_class(-a, 2, 0);
    }
    for (int p = 2; p*p <= LAST; ++p) {
        if (!composite[p])
            for (int q = p*p; q <= LAST; q += p) composite[q] = 1;
    }
}

static void sieve_prime(int p) {
    Hit hits[2*LANES];
    int count = 0, x = 1, inverse = 1, period = 0;
    for (int j = 0; j <= p/2; ++j) {
        int h = x+inverse;
        if (h >= p) h -= p;
        if (p <= 2*TOP) {
            for (int u = -TOP; u <= TOP; u += 6) {
                if ((h+u)%p == 0) {
                    assert(count < 2*LANES);
                    hits[count++] = (Hit){u, j};
                }
            }
        } else if (h <= TOP || p-h <= TOP) {
            int u = h <= TOP ? -h : p-h;
            if (abs(u)%6 == 3) {
                assert(count < 2*LANES);
                hits[count++] = (Hit){u, j};
            }
        }
        int next = x+x;
        if (next >= p) next -= p;
        if (x == p-1 || next == inverse) {
            period = 2*j+(next == inverse);
            phase_count += j+1;
            break;
        }
        x = next;
        inverse = (inverse+(inverse%2)*p)/2;
    }
    assert(period && (p-1)%period == 0);
    for (int j = 0; j < count; ++j) {
        int s = hits[j].phase;
        clear_class(hits[j].u, period, s);
        if (s && 2*s != period) clear_class(hits[j].u, period, period-s);
    }
    contacts += count;
    prime_count++;
}

static void publish(int stage) {
    for (int plan = 0; plan < 2; ++plan) {
        for (int sign = 0; sign < 2; ++sign) {
            int counts[BINS] = {0};
            for (int lane = 0; lane < LANES; ++lane) {
                Row *line = &rows[sign][lane];
                int width = line->width[plan];
                for (int pos = 0; pos < width; pos += 64) {
                    uint64_t marks = line->struck[pos/64];
                    int left = width-pos;
                    int bits = left < 64 ? left : 64;
                    if (bits < 64) marks &= (UINT64_C(1)<<bits)-1;
                    counts[pos/BAND] += bits-__builtin_popcountll(marks);
                }
            }
            printf("%d %d %d", stage, plan, sign);
            for (int i = 0; i < BINS; ++i) printf(" %d", counts[i]);
            putchar('\n');
        }
    }
    fprintf(stderr, "stage %d primes %d phases %llu contacts %llu CPU %.4f\n",
            stage, prime_count, (unsigned long long)phase_count,
            (unsigned long long)contacts, (double)clock()/CLOCKS_PER_SEC);
}

static int direct(int r, int u) {
    if (abs(u) == 123 && r%5 == 0) return 0;
    if (u < 0 && square(-u-2) && r%2 == 0) return 0;
    for (int p = 5; p <= LAST; p += 2) {
        if (composite[p]) continue;
        int64_t x = 1, a = 2;
        for (int e = r; e; e /= 2) {
            if (e%2) x = x*a%p;
            a = a*a%p;
        }
        if ((x*x+u*x+1)%p == 0) return 0;
    }
    return 1;
}

static void check(void) {
    int tests = 0, passing = 0;
    for (int u = -TOP; u <= TOP; u += 6) {
        Row *line = row(u);
        int width = line->width[1];
        if (width) {
            int offsets[] = {0, width/3, width/2, width-1};
            for (int j = 0; j < 4; ++j) {
                int i = offsets[j];
                int bit = (line->struck[i/64] >> (i%64)) & 1;
                assert(direct(START+i, u) == !bit);
                tests++;
                passing += !bit;
            }
        }
        free(line->struck);
    }
    fprintf(stderr, "direct cases %d passing %d\n", tests, passing);
}

int main(void) {
    prepare();
    publish(0);
    for (int p = 5; p <= (1<<14); p += 2) {
        if (!composite[p]) sieve_prime(p);
    }
    publish(14);
    int count;
    if (scanf("%d", &count) != 1 || count < 0 || count > 10000) abort();
    for (int i = 0; i < count; ++i) {
        int u, d, j;
        if (scanf("%d%d%d", &u, &d, &j) != 3) abort();
        assert(d > 0 && d <= 192 && j >= 0 && j < d);
        clear_class(u, d, j);
    }
    publish(192);
    for (int depth = 15; depth <= 17; ++depth) {
        for (int p = (1<<(depth-1))+1; p <= (1<<depth); p += 2) {
            if (!composite[p]) sieve_prime(p);
        }
        publish(depth);
    }
    check();
    return 0;
}
