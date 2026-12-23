// Growing signed power witnesses on the physical TF17 survivor list.
#include <stdlib.h>
#define QUARTICBATCH_LIBRARY
#include "prime_norm_window_wheel_quarticbatch.c"

enum { BITS = 24, LEVELS = 7, RADIX = 4096, MOD_CAP = 85761 };
static const int levels[LEVELS] = {8, 12, 16, 18, 20, 22, BITS};
static uint16_t pooled[1 << BITS];
static uint32_t codes[LENGTH/2], scratch[LENGTH/2], sizes[LENGTH+1];

typedef struct {
    int period;
    uint8_t *negative;
} Sign;

typedef struct {
    Sign minus, plus;
} Pair;

static Pair tables[10][9];
static uint64_t positions;

static int symbol(unsigned x, unsigned h) {
    int result = 1;
    x %= h;
    while (x) {
        int shift = __builtin_ctz(x);
        x >>= shift;
        if ((shift&1) && ((h&7) == 3 || (h&7) == 5)) result = -result;
        if ((x&h&3) == 3) result = -result;
        unsigned next = h%x;
        h = x;
        x = next;
    }
    return h == 1 ? result : 0;
}

static Sign prepare_sign(int v, int m, int r, int epsilon) {
    int s = (v%3+3)%3 == 2 ? 1 : -1;
    int x = (m&1) ? epsilon : 1;
    for (int j = 0; j < abs(r); ++j) x *= -2;
    int a = x*x*x*x+v*x*x+1+s*(r < 0 ? x : x*x*x);
    assert(a && abs(a) <= MOD_CAP);
    int h = abs(a) >> __builtin_ctz((unsigned)abs(a));
    uint8_t values[2*MOD_CAP];
    int z = 1%h, n = 0;
    do {
        int result = symbol((unsigned)(1+h-epsilon*z), (unsigned)h);
        int t_sign = (n&1) ? -1 : 1;
        if (a < 0 && t_sign == epsilon) result = -result;
        assert(n < 2*MOD_CAP);
        values[n++] = result == 0 ? 2 : result < 0;
        z = (2*(h-z))%h;
    } while (z != 1%h || (n&1));
    Sign table = {n, malloc((size_t)n)};
    assert(table.negative);
    memcpy(table.negative, values, (size_t)n);
    positions += n;
    return table;
}

static void setup_tables(int v) {
    for (int m = 1; m <= 9; ++m) {
        int low = m == 1 ? -2 : -(m/2);
        int high = m == 1 ? 1 : (m-1)/2;
        for (int r = low; r <= high; ++r) {
            Pair *p = &tables[m][r+4];
            p->minus = prepare_sign(v, m, r, 1);
            p->plus = prepare_sign(v, m, r, -1);
        }
    }
}

static void release_tables(void) {
    for (int m = 1; m <= 9; ++m) {
        for (int i = 0; i < 9; ++i) {
            free(tables[m][i].minus.negative);
            free(tables[m][i].plus.negative);
        }
    }
    memset(tables, 0, sizeof(tables));
}

static inline uint32_t pair_bits(int m, int r, int e) {
    Pair *p = &tables[m][r+4];
    unsigned minus = p->minus.negative[e%p->minus.period];
    unsigned plus = p->plus.negative[e%p->plus.period];
    assert(minus < 2 && plus < 2);
    return 2*minus+plus;
}

static uint32_t signature(int a) {
    uint32_t code = 0;
    for (int m = 1; m <= 9; ++m) {
        int e = (a+m/2)/m;
        code = (code<<2) | pair_bits(m, a-m*e, e);
    }
    code = (code<<2) | pair_bits(1, 1, a-1);
    code = (code<<2) | pair_bits(1, -1, a+1);
    return (code<<2) | pair_bits(1, -2, a+2);
}

static void radix_pass(const uint32_t *in, uint32_t *out, int n, int shift) {
    int start[RADIX] = {0};
    for (int i = 0; i < n; ++i) ++start[(in[i]>>shift)&(RADIX-1)];
    int cursor = 0;
    for (int j = 0; j < RADIX; ++j) {
        int count = start[j];
        start[j] = cursor;
        cursor += count;
    }
    for (int i = 0; i < n; ++i) out[start[(in[i]>>shift)&(RADIX-1)]++] = in[i];
}

static void record_size(int n, int *largest) {
    assert(n >= 0 && n <= LENGTH);
    if (!n) return;
    ++sizes[n];
    if (n > *largest) *largest = n;
}

static void emit_sizes(int group, int bits, int largest) {
    printf("sizes %d %d", group, bits);
    for (int i = 1; i <= largest; ++i) {
        if (sizes[i]) printf(" %d %u", i, sizes[i]);
        sizes[i] = 0;
    }
    putchar('\n');
}

static void within_row(int row, int parity) {
    int n = 0;
    for (int j = parity; j < width[row]; j += 2) {
        if ((hit[0][row][j/64] >> (j%64))&1) continue;
        uint32_t code = signature(FIRST+j);
        if (n == 0 || n%32768 == 123)
            printf("probe %d %d %u\n", multiplier[row], FIRST+j, code);
        assert(pooled[code] < UINT16_MAX);
        ++pooled[code];
        codes[n++] = code;
    }
    radix_pass(codes, scratch, n, 0);
    radix_pass(scratch, codes, n, 12);
    for (int i = 0; i < LEVELS; ++i) {
        int shift = BITS-levels[i], largest = 0;
        for (int left = 0; left < n; ) {
            int right = left+1;
            while (right < n && codes[right]>>shift == codes[left]>>shift) ++right;
            record_size(right-left, &largest);
            left = right;
        }
        emit_sizes(2*row+parity, levels[i], largest);
    }
}

static void full_pool(void) {
    for (int i = 0; i < LEVELS; ++i) {
        int width = 1 << (BITS-levels[i]), largest = 0;
        for (int j = 0; j < (1<<BITS); j += width) {
            int n = 0;
            for (int u = j; u < j+width; ++u) n += pooled[u];
            record_size(n, &largest);
        }
        emit_sizes(-1, levels[i], largest);
    }
}

int main(void) {
    init();
    uint64_t before = now();
    sieve(LOWER);
    report();
    uint64_t after = now(), setup = 0;
    for (int row = 0; row < ROWS; ++row) {
        uint64_t start = now();
        setup_tables(multiplier[row]);
        setup += now()-start;
        within_row(row, 0);
        within_row(row, 1);
        release_tables();
    }
    uint64_t grouped = now();
    full_pool();
    printf("timing %" PRIu64 " %" PRIu64 " %" PRIu64 " %" PRIu64 " %" PRIu64 "\n",
           after-before, setup, grouped-after-setup, now()-grouped, positions);
    return 0;
}
