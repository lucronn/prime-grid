/* Timed expansion of two fixed test steps on a dummy start vector. */
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

#define WORDS (438000000 / 64)
#define LANES 8

static uint64_t mul_t(uint64_t x) {
    return (x << 1) ^ ((x >> 63) * UINT64_C(27));
}

static uint64_t multiply(uint64_t x, uint64_t y) {
    uint64_t out = 0;
    while (y) {
        if (y & 1) out ^= x;
        x = mul_t(x);
        y >>= 1;
    }
    return out;
}

static void advance(uint64_t *state, uint64_t a, uint64_t b) {
    uint64_t lane[LANES], jump = 1;
    for (size_t i = 0; i < LANES; ++i) {
        lane[i] = multiply(b, jump);
        jump = multiply(a, jump);
    }
    /* Precompute the linear map of multiplication by a^LANES per byte. */
    uint64_t table[8][256];
    for (size_t j = 0; j < 8; ++j) {
        table[j][0] = 0;
        for (size_t bit = 1; bit < 256; bit *= 2) {
            for (size_t u = 0; u < bit; ++u)
                table[j][u + bit] = table[j][u] ^ jump;
            jump = mul_t(jump);
        }
    }
    size_t base = 0;
    for (; base + LANES <= WORDS; base += LANES) {
        for (size_t i = 0; i < LANES; ++i) {
            uint64_t word = lane[i], next = 0;
            state[base+i] ^= word;
            for (size_t j = 0; j < 8; ++j) {
                next ^= table[j][word & 255];
                word >>= 8;
            }
            lane[i] = next;
        }
    }
    for (size_t i = 0; base+i < WORDS; ++i)
        state[base+i] ^= lane[i];
}

int main(void) {
    uint64_t *state = calloc(WORDS, sizeof(*state));
    if (!state) return 1;
    const uint64_t steps[][2] = {
        {UINT64_C(0x385a10765423ef90), UINT64_C(0x752f89b3ac20fed1)},
        {UINT64_C(0x9d085fe0716728c1), UINT64_C(0xf450931835de0417)}
    };
    for (size_t step = 0; step < 2; ++step) {
        struct timespec start, end;
        if (clock_gettime(CLOCK_MONOTONIC, &start)) return 2;
        advance(state, steps[step][0], steps[step][1]);
        if (clock_gettime(CLOCK_MONOTONIC, &end)) return 2;
        double seconds = (end.tv_sec-start.tv_sec)+(end.tv_nsec-start.tv_nsec)*1e-9;
        uint64_t sum = 0;
        for (size_t i = 0; i < WORDS; ++i) sum ^= state[i];
        printf("%.9f %" PRIu64 " %" PRIu64 " %" PRIu64 " %" PRIu64 " %" PRIu64 "\n",
               seconds, steps[step][0], steps[step][1], state[WORDS/2],
               state[WORDS-1], sum);
    }
    free(state);
    return 0;
}
