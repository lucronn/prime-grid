// Independent check of both quartic signs, before the Jacobi filter.
#include <assert.h>
#include <stdint.h>
#include <stdio.h>

enum {
    FIRST = 83048202, BIN = 4096, BINS = 53, LIMIT = BIN*BINS,
    RADIUS = 239, MAX_ROWS = 2*(2*RADIUS+1), LOWER = 1<<17, UPPER = 1<<18
};
static const int probes[] = {0, 26, 52};
static uint64_t live[MAX_ROWS][LIMIT/64];
static int lookup[2*RADIUS+1][2], width[MAX_ROWS];
static unsigned char composite[UPPER+1];

static int initialize(void) {
    for (int i = 0; i <= 2*RADIUS; ++i) lookup[i][0] = lookup[i][1] = -1;
    int rows;
    assert(scanf("%d", &rows) == 1 && rows > 0 && rows <= MAX_ROWS);
    for (int i = 0; i < rows; ++i) {
        int v, s;
        assert(scanf("%d%d%d", &v, &s, &width[i]) == 3);
        assert(v >= -RADIUS && v <= RADIUS && (s == 1 || s == -1));
        assert(width[i] >= 0 && width[i] <= LIMIT);
        int *cell = &lookup[v+RADIUS][s > 0];
        assert(*cell == -1);
        *cell = i;
        int full = width[i]/64, tail = width[i]%64;
        for (int j = 0; j < full; ++j) live[i][j] = UINT64_MAX;
        if (tail) live[i][full] = (UINT64_C(1)<<tail)-1;
    }
    for (int p = 2; p*p <= UPPER; ++p)
        if (!composite[p])
            for (int j = p*p; j <= UPPER; j += p) composite[j] = 1;
    return rows;
}

static inline void strike(int row, int start, int stride) {
    if (row < 0) return;
    for (int j = start; j < width[row]; j += stride)
        live[row][j/64] &= ~(UINT64_C(1)<<(j%64));
}

// y=(-2)^a, h=(p-1)/2. Euler's criterion gives y(a+h)=y(a)
// for p=1,3 mod 8 and -y(a) for p=5,7 mod 8. In the latter case
// the second half of the period uses the opposite physical sign.
static inline void mark(int residue, int positive, int p, int start) {
    if (residue > RADIUS && residue < p-RADIUS) return;
    int h = (p-1)/2;
    int first = residue;
    while (first-p >= -RADIUS) first -= p;
    for (int v = first; v <= RADIUS; v += p) {
        const int *rows = lookup[v+RADIUS];
        if (p & 4) {
            strike(rows[positive], start, p-1);
            strike(rows[!positive], start < h ? start+h : start-h, p-1);
        } else {
            strike(rows[positive], start < h ? start : start-h, h);
        }
    }
}

static void half_period(int p) {
    int h = (p-1)/2;
    int start = (p-1-FIRST%(p-1))%(p-1);
    int y = 1, square = 1, inverse = 1;
    for (int i = 0; i < h; ++i) {
        // y^4+s*y^3+v*y^2+1=0 iff v=-y^2-y^(-2)-s*y.
        int center = p-square-inverse;
        if (center < 0) center += p;
        int plus = center-y, minus = center+y;
        mark(plus < 0 ? plus+p : plus, 1, p, start);
        mark(minus >= p ? minus-p : minus, 0, p, start);
        if (++start == p-1) start = 0;
        y = p-2*y;
        if (y < 0) y += p;
        square *= 4;
        if (square >= 2*p) square -= 2*p;
        if (square >= p) square -= p;
        // Choose the multiple of p that makes the sum divisible by four.
        int correction = (-(inverse&3)*(p&3))&3;
        inverse = (inverse+correction*p)/4;
    }
    assert(square == 1 && inverse == 1 && y == (p&4 ? p-1 : 1));
}

static int power(int x, int n, int p) {
    int64_t result = 1, base = x;
    for (; n; n >>= 1) {
        if (n&1) result = result*base%p;
        base = base*base%p;
    }
    return (int)result;
}

// Directly scan selected bins through TF18. Compute X=2^a instead of y
// and change the cubic sign with the actual parity of a. Each residue
// has at most one representative in [-239,239] for these larger primes.
static void extra_bin(int p, int bin) {
    int begin = bin*BIN;
    int x = power(2, FIRST+begin, p);
    int inverse = power(x, p-3, p);
    for (int j = begin; j < begin+BIN; ++j) {
        int center = (int)((RADIUS-(int64_t)x*x-inverse)%p);
        if (center < 0) center += p;
        int plus = center-x, minus = center+x;
        if (plus < 0) plus += p;
        if (minus >= p) minus -= p;
        int odd = (FIRST+j)&1;
        if (plus <= 2*RADIUS) strike(lookup[plus][!odd], j, LIMIT);
        if (minus <= 2*RADIUS) strike(lookup[minus][odd], j, LIMIT);
        x = (2*x)%p;
        for (int k = 0; k < 2; ++k) inverse = (inverse+(inverse&1)*p)/2;
    }
}

static int survivors(int row, int bin) {
    int count = 0;
    for (int j = 0; j < BIN/64; ++j)
        count += __builtin_popcountll(live[row][bin*(BIN/64)+j]);
    return count;
}

int main(void) {
    int rows = initialize();
    int primes = 2; // Every input is coprime to 2 and 3 by construction.
    for (int p = 5; p <= LOWER; p += 2) {
        if (composite[p]) continue;
        half_period(p);
        ++primes;
    }
    assert(primes == 12251);
    for (int i = 0; i < rows; ++i) {
        printf("17 %d", i);
        for (int j = 0; j < BINS; ++j) printf(" %d", survivors(i,j));
        putchar('\n');
    }
    for (int p = LOWER+1; p <= UPPER; p += 2) {
        if (composite[p]) continue;
        for (size_t j = 0; j < sizeof(probes)/sizeof(probes[0]); ++j)
            extra_bin(p, probes[j]);
        ++primes;
    }
    assert(primes == 23000);
    for (int i = 0; i < rows; ++i) {
        printf("18 %d", i);
        for (size_t j = 0; j < sizeof(probes)/sizeof(probes[0]); ++j)
            printf(" %d", survivors(i,probes[j]));
        putchar('\n');
    }
}
