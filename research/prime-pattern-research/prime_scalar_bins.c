// Measure only the final two-moment reduction on synthetic prime-row summaries.
#include <assert.h>
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include <time.h>

enum { SLOTS = (1u << 21) - 1, SIZE = 1u << 18, WORDS = (SLOTS+1)/64 };

struct summary {
    uint32_t count, moment;
};
static struct summary input[SIZE];
static uint64_t bitmap[WORDS], expected[WORDS];

static uint32_t random_word(void) {
    static uint64_t state = 20261219;
    state = state * UINT64_C(6364136223846793005) + 1;
    return state >> 32;
}

static uint32_t position(struct summary row) {
    // For an odd x, x*x = 1 mod 8. Each step doubles the number of valid bits.
    uint32_t x = row.count | 1u;
    uint32_t reciprocal = x;
    for (int j = 0; j < 3; ++j)
        reciprocal *= 2u-x*reciprocal;
    return (reciprocal * row.moment) & SLOTS;
}

static int decode(void) {
    uint32_t invalid = 0;
    for (size_t j = 0; j < SIZE; ++j) {
        uint32_t slot = position(input[j]);
        uint64_t odd = input[j].count & 1u;
        invalid |= (slot == SLOTS) & odd;
        bitmap[slot/64] ^= odd << (slot%64);
    }
    return invalid;
}

static void pilot(int mixed) {
    memset(expected, 0, sizeof expected);
    unsigned hits = 0;
    for (size_t j = 0; j < SIZE; ++j) {
        uint32_t count = (random_word() & SLOTS) | (mixed ? 0u : 1u);
        uint32_t slot = random_word() % SLOTS;
        input[j] = (struct summary){count, (count*slot) & SLOTS};
        if (count & 1u) {
            assert(position(input[j]) == slot);
            expected[slot/64] ^= UINT64_C(1) << (slot%64);
            ++hits;
        }
    }
    printf("%s %u", mixed ? "mixed" : "odd", hits);
    for (int pass = 0; pass < 5; ++pass) {
        memset(bitmap, 0, sizeof bitmap);
        clock_t start = clock();
        int invalid = decode();
        clock_t elapsed = clock()-start;
        assert(!invalid && memcmp(bitmap, expected, sizeof bitmap) == 0);
        printf(" %.6f", 1e9*(double)elapsed/CLOCKS_PER_SEC/SIZE);
    }
    putchar('\n');
    input[0] = (struct summary){3, (3*SLOTS) & SLOTS};
    assert(decode() == 1);
}

int main(void) {
    pilot(0);
    pilot(1);
    return 0;
}
