// Exclude upper-wedge boundary hits on both signed quartic bands.
#include <assert.h>
#include <gmp.h>
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

#if defined(NDEBUG) || GMP_NUMB_BITS != 64
#error This replay requires assertions and 64-bit GMP limbs.
#endif

enum { LOW = 83048202, HIGH = LOW + 26*4096 - 1, GUARD = 64 };

static uint64_t window(const mpz_t root, unsigned offset) {
    unsigned index = offset/64, remainder = offset%64;
    uint64_t value = mpz_getlimbn(root, index) >> remainder;
    if (remainder)
        value |= mpz_getlimbn(root, index+1) << (64-remainder);
    return value;
}

static uint64_t serial(const mpz_t root, unsigned offset) {
    uint64_t value = 0;
    for (unsigned j = 0; j < 64; ++j)
        value |= (uint64_t)mpz_tstbit(root, offset+j) << j;
    return value;
}

static uint64_t distance(uint64_t value) {
    return value < -value ? value : -value;
}

static int by_word(uint64_t center, const unsigned char *squares) {
    int hits = 0;
    for (int r = -88; r <= 88; ++r) {
        uint64_t h = center+(uint64_t)r;
        uint64_t difference = 2*h*h-1;
        if (difference <= 177*177 && squares[difference])
            hits++;
    }
    return hits;
}

static uint64_t nearest(uint64_t center, uint64_t increment) {
    uint64_t best = UINT64_MAX;
    uint64_t value = center-957*increment;
    for (int v = -239; v <= 239; ++v) {
        uint64_t gap = distance(value);
        if (gap < best) best = gap;
        value += 4*increment;
    }
    return best;
}

int main(int argc, char **argv) {
    int high = HIGH;
    if (argc == 2) high = atoi(argv[1]);
    assert(argc <= 2 && high >= 80 && high <= HIGH);
    int low = high < LOW ? 80 : LOW;
    unsigned precision = 2*high-1+GUARD;
    mpz_t root, power;
    mpz_inits(root, power, NULL);
    mpz_setbit(power, 2*precision+1);
    clock_t start = clock();
    mpz_sqrt(root, power);
    mpz_clear(power);
    clock_t built = clock();
    assert(mpz_sizeinbase(root, 2) == precision+1);
    uint64_t increment = serial(root, precision-60);
    assert(increment == UINT64_C(1630477228166597776));
    unsigned char squares[177*177+1] = {0};
    for (int j = 1; j <= 177; j += 2) squares[j*j] = 1;
    for (int r = -88; r <= 88; ++r)
        assert(by_word(1-(uint64_t)r, squares) > 0);
    for (int v = -239; v <= 239; ++v)
        assert(nearest(-(uint64_t)(4*v-1)*increment+1024, increment) <= 1024);

    uint64_t closest = UINT64_MAX;
    int close_a = 0, close_t = 0, modular_hits = 0, real_hits = 0;
    int checked = 0;
    for (int a = low; a <= high; ++a) {
        unsigned u = precision-(2*a-1), v = precision-(a-2);
        uint64_t large = window(root, u), small = window(root, v);
        uint64_t frac_large = serial(root, u-GUARD), frac_small = serial(root, v-GUARD);
        if (a == low || a == high || !(a%512)) {
            assert(large == serial(root, u) && small == serial(root, v));
            assert(frac_large == window(root, u-GUARD) && frac_small == window(root, v-GUARD));
            checked++;
        }
        for (int t = -1; t <= 1; t += 2) {
            int hits = by_word(t == 1 ? large+small : large-small, squares);
            uint64_t gap = nearest(t == 1 ? frac_large+frac_small : frac_large-frac_small, increment);
            if (gap < closest) {
                closest = gap;
                close_a = a;
                close_t = t;
            }
            if (hits && gap <= 1024) printf("unresolved %d %d\n", a, t);
            modular_hits += hits;
            real_hits += gap <= 1024;
        }
    }
    printf("range %d %d root bits %u extraction checks %d\n", low, high, precision+1, checked);
    printf("signed centers %d modular hits %d real hits %d\n",
           2*(high-low+1), modular_hits, real_hits);
    printf("closest word %" PRIu64 " at %d %d, last word %" PRIu64 "\n",
           closest, close_a, close_t, window(root, 0));
    printf("root CPU %.6f scan CPU %.6f\n", (built-start)/(double)CLOCKS_PER_SEC,
           (clock()-built)/(double)CLOCKS_PER_SEC);
    mpz_clear(root);
    return 0;
}
