// Direct binary binomial product for the 31-turn quarter-period replay.
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef uint64_t word;

static void binomial(word *out, const word *in, unsigned count, unsigned shift) {
    // Two contiguous runs of source words straddle the cyclic boundary.
    unsigned offset = shift / 64, low = shift % 64;
    for (unsigned start = 0; start < count; ) {
        unsigned src = (start + count - offset) % count;
        unsigned run = count - src;
        if (run > count - start) run = count - start;
        word previous = in[src ? src-1 : count-1];
        for (unsigned k = 0; k < run; ++k) {
            word current = in[src+k];
            out[start+k] = in[start+k] ^ (current << low) ^ (previous >> (64-low));
            previous = current;
        }
        start += run;
    }
}

int main(int argc, char **argv) {
    if (argc != 2 || (strcmp(argv[1], "1") && strcmp(argv[1], "3"))) return 2;
    const unsigned step = 512*31*(unsigned)atoi(argv[1]);
    const unsigned period = 31*step, count = period/64;
    word *product = calloc(count, sizeof(word)), *next = calloc(count, sizeof(word));
    if (!product || !next) return 1;
    product[0] = 1;
    for (unsigned n = 1; n < period/4; ++n) {
        if (n % 31 == 0) continue;
        if (n % 2 == 0 ? n % 32 != 16 : n % 16 == 5 || n % 16 == 11) continue;
        // Surviving shifts are odd or 16 modulo 32, never multiples of 64.
        binomial(next, product, count, n);
        word *tmp = product;
        product = next;
        next = tmp;
    }
    for (unsigned r = 5; r < step; r += 16) {
        if (r % 31 == 0) continue;
        uint32_t response = 0;
        for (unsigned i = 0; i < 31; ++i) {
            unsigned pos = r + i*step;
            response |= (uint32_t)((product[pos/64] >> (pos%64)) & 1) << i;
        }
        printf("%u %" PRIx32 "\n", r, response);
    }
    free(product);
    free(next);
    return 0;
}
