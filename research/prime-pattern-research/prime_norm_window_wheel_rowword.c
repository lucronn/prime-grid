/* Finite binary rank stream. Inputs to this timing are row answers. */
#include <assert.h>
#include <stdint.h>
#include <inttypes.h>
#include <stdio.h>
#include <string.h>
#include <time.h>

enum { LENGTH = 325176, DEGREE = 19 };
static const uint32_t field = 0x80027;
static const uint64_t recurrence = UINT64_C(0x96023c4069);

/* Fixture storage only. The stream and decoder use a constant number of words. */
static uint64_t tags[LENGTH];
static uint64_t rows[LENGTH];
static unsigned char counts[LENGTH];

static uint64_t advance(uint64_t w) {
    w <<= 1;
    return (w >> 39) ? w ^ recurrence : w;
}

static uint32_t forward(uint32_t a) {
    a <<= 1;
    return (a >> DEGREE) ? a ^ field : a;
}

static uint32_t backward(uint32_t a) {
    return ((a & 1) ? a ^ field : a) >> 1;
}

static uint32_t product(uint32_t a, uint32_t b) {
    uint32_t value = 0;
    while (b) {
        if (b & 1) value ^= a;
        a = forward(a);
        b >>= 1;
    }
    return value;
}

typedef struct {
    int count;
    int rank[2];
} Result;

static Result decode(uint64_t w) {
    Result empty = {0, {0, 0}};
    if (!w || w >> 39) return empty;
    uint32_t a = 0, b = 0, parity = 0;
    for (int i = 38; i >= 0; i--) {
        uint32_t bit = (w >> i) & 1;
        parity ^= bit;
        a = forward(a) ^ bit;
        b = backward(b) ^ bit;
    }
    if (!a || !b) return empty;
    uint32_t ab = product(a, b);
    uint64_t tag = 1, check = 0;
    Result result = empty;
    for (int i = 0; i < LENGTH; i++) {
        if (parity ? tag == w : (a ^ b) == ab) {
            if (result.count == 2) return empty;
            result.rank[result.count++] = i;
            check ^= tag;
        }
        a = backward(a);
        b = forward(b);
        tag = advance(tag);
    }
    if (result.count != 2 - (int)parity || check != w) return empty;
    return result;
}

static uint32_t draw(uint32_t *seed) {
    *seed = *seed * 1664525u + 1013904223u;
    return *seed;
}

static void place(int i, uint32_t *seed) {
    int q = (int)(((uint64_t)draw(seed) * (i+1)) >> 32);
    rows[i-q] ^= tags[q];
    counts[i]++;
}

static uint64_t sweep(void) {
    uint64_t w = 0;
    for (int b = LENGTH-1; b >= 0; b--) w = advance(w) ^ rows[b];
    return w;
}

static void batch(uint32_t seed) {
    const int cases[][3] = {
        {-1,-1,-1}, {0,-1,-1}, {LENGTH-1,-1,-1}, {0,LENGTH-1,-1},
        {32767,32768,-1}, {47,262139,-1}, {1,19,LENGTH-1},
        {4801,73119,322287}
    };
    const int ncases = (int)(sizeof cases / sizeof cases[0]);
    clock_t setup = 0, evaluation = 0, decoding = 0;
    uint64_t digest = 0;
    int flipped = 0, missing = 0;
    uint32_t initial = seed;
    for (int j = 0; j < ncases; j++) {
        clock_t start = clock();
        memset(rows, 0, sizeof rows);
        memset(counts, 0, sizeof counts);
        int stride = (j & 1) ? 1 : 127;
        for (int i = 0; i < LENGTH; i += stride) {
            place(i, &seed);
            place(i, &seed);
        }
        int hits = 0;
        while (hits < 3 && cases[j][hits] >= 0) {
            place(cases[j][hits], &seed);
            hits++;
        }
        clock_t ready = clock();
        uint64_t word = sweep();
        clock_t read = clock();
        Result got = decode(word);
        clock_t end = clock();
        setup += ready-start;
        evaluation += read-ready;
        decoding += end-read;
        uint64_t reference = 0, wrong_way = 0, no_shift = 0;
        for (int i = 0; i < LENGTH; i++) {
            if (counts[i] & 1) reference ^= tags[i];
            wrong_way = advance(wrong_way) ^ rows[i];
            no_shift ^= rows[i];
        }
        flipped += word != wrong_way;
        missing += word != no_shift;
        assert(word == reference);
        assert(got.count == (hits == 3 ? 0 : hits));
        for (int k = 0; k < got.count; k++) assert(got.rank[k] == cases[j][k]);
        digest = advance(digest) ^ word;
    }
    assert(flipped && missing);
    double scale = 1e3 / CLOCKS_PER_SEC;
    printf("seed %" PRIu32 " cases %d controls %d %d digest %" PRIx64
           " fixture %.3f ms stream %.3f ms decode %.3f ms\n",
           initial, ncases, flipped, missing, digest, setup*scale,
           evaluation*scale, decoding*scale);
}

int main(void) {
    clock_t start = clock();
    uint64_t tag = 1;
    for (int i = 0; i < LENGTH; i++) {
        tags[i] = tag;
        tag = advance(tag);
    }
    printf("tags %.3f ms\n", 1e3*(clock()-start)/CLOCKS_PER_SEC);
    assert(!decode(tag).count && !decode(recurrence).count);
    batch(2026122003);
    batch(2026122004);
    return 0;
}
