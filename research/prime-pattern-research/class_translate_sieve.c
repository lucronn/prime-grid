// Necessary local square conditions, with no target integers constructed.
#include <assert.h>
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

enum { N = 332192807, LIMIT = 1 << 28, ROOT = 1 << 14, SEGMENT = 1 << 16,
       BATCH = 12, FILTERS = 48, GRID = 65535 };

static unsigned char composite[SEGMENT];
static uint32_t primes[ROOT], count;
static uint32_t split[FILTERS], split_count;

static uint32_t power_two(uint32_t exponent, uint32_t p) {
    uint64_t z = 1;
    for (int j = 28; j >= 0; --j)
        z = ((z*z) << ((exponent >> j) & 1)) % p;
    return (uint32_t)z;
}

static int splits(uint32_t q) {
    for (uint32_t j = 0; primes[j] <= 30; ++j) {
        if (primes[j] == 3) continue;
        uint64_t a = primes[j], b = 1;
        for (uint32_t e = q/2; e; e >>= 1) {
            if (e & 1) b = (b*a) % q;
            a = (a*a) % q;
        }
        if (b != 1) return 0;
    }
    return 1;
}

static void prime_census(int scaled) {
    for (uint32_t p = 2; p < ROOT; ++p) {
        if (composite[p]) continue;
        primes[count++] = p;
        for (uint32_t j = p*p; j < ROOT; j += p) composite[j] = 1;
    }
    assert(count == 1900);
    uint32_t total = 1, allowed = 0;
    uint64_t sum = 2, allowed_sum = 0;
    for (uint32_t lo = 0; lo < LIMIT; lo += SEGMENT) {
        memset(composite, 0, sizeof composite);
        for (uint32_t j = 1; j < count; ++j) {
            uint32_t p = primes[j];
            if (p*p >= lo+SEGMENT) break;
            uint32_t start = ((lo+p-1)/p)*p;
            if (start < p*p) start = p*p;
            if (!(start & 1)) start += p;
            for (uint32_t t = start; t < lo+SEGMENT; t += 2*p)
                composite[t-lo] = 1;
        }
        for (uint32_t r = 1; r < SEGMENT; r += 2) {
            uint32_t p = lo+r;
            if (p == 1 || composite[r]) continue;
            ++total;
            sum += p;
            if (scaled) {
                uint32_t index = p-power_two((N-3)/2, p);
                if (index <= 3) printf("triple %u %u\n", p, index);
                if (p <= 127 || index > 127) continue;
                printf("eligible %u %u\n", p, index);
            } else {
                if (p > 30 && split_count < FILTERS && splits(p)) split[split_count++] = p;
                if (p <= ROOT || (p > GRID && p-power_two(N-18, p) > GRID)) continue;
            }
            ++allowed;
            allowed_sum += p;
        }
        if (lo+SEGMENT == (1 << 20))
            printf("through 2^20 allowed %u sum %" PRIu64 "\n", allowed, allowed_sum);
    }
    assert(total == 14630843 && sum == UINT64_C(1906816620981654));
    printf("primes %u sum %" PRIu64 " allowed %u sum %" PRIu64,
           total, sum, allowed, allowed_sum);
    if (scaled) {
        printf("\n");
    } else {
        assert(split_count == FILTERS);
        printf(" bound %u\n", count+allowed);
    }
}

static uint16_t *make_table(uint32_t q) {
    assert(q > 240);
    unsigned char *square = calloc(q, 1);
    uint16_t *mask = calloc(q, sizeof *mask);
    assert(square && mask);
    for (uint64_t t = 0; t <= q/2; ++t) square[t*t % q] = 1;
    uint32_t step = power_two(N-2, q), residue = 0;
    for (uint32_t k = 0; k < q; ++k) {
        for (uint32_t x = 1; x <= 15; ++x) {
            uint32_t value = residue+x*(x+1);
            if (value >= q) value -= q;
            mask[k] |= square[value] << (x-1);
        }
        residue += step;
        if (residue >= q) residue -= q;
    }
    free(square);
    return mask;
}

struct survivor { uint32_t k; uint16_t shifts; };

static void ordinary(void) {
    struct survivor *pool = NULL;
    uint32_t size = 0, capacity = 0;
    for (uint32_t end = BATCH; end <= FILTERS; end += BATCH) {
        uint16_t *tables[BATCH];
        const uint32_t *q = split + end-BATCH;
        for (uint32_t j = 0; j < BATCH; ++j) tables[j] = make_table(q[j]);
        uint32_t input = end == BATCH ? (LIMIT+2)/3 : size;
        uint64_t pairs = 0, sum = 0;
        size = 0;
        for (uint32_t i = 0; i < input; ++i) {
            uint32_t k = end == BATCH ? 3*i+1 : pool[i].k;
            uint16_t shifts = end == BATCH ? 0x7fff : pool[i].shifts;
            for (uint32_t j = 0; j < BATCH && shifts; ++j)
                shifts &= tables[j][k % q[j]];
            if (!shifts) continue;
            if (size == capacity) {
                capacity = capacity ? 2*capacity : 4096;
                pool = realloc(pool, capacity*sizeof *pool);
                assert(pool);
            }
            pool[size++] = (struct survivor){k, shifts};
            pairs += __builtin_popcount(shifts);
            sum += k;
        }
        printf("split %u last %u inputs %u surviving k %u pairs %" PRIu64
               " sum k %" PRIu64 "\n", end, q[BATCH-1], input, size, pairs, sum);
        if (end == BATCH) {
            uint32_t prefix = 0, shift_sum = 0;
            while (prefix < size && pool[prefix].k <= (1 << 16))
                shift_sum += pool[prefix++].shifts;
            printf("split prefix through 2^16 %u mask sum %u\n", prefix, shift_sum);
        }
        for (uint32_t j = 0; j < BATCH; ++j) free(tables[j]);
    }
    free(pool);
}

int main(int argc, char **argv) {
    int scaled = argc == 2 && strcmp(argv[1], "--scaled") == 0;
    if (argc != 1 && !scaled) return 2;
    clock_t start = clock();
    prime_census(scaled);
    clock_t middle = clock();
    if (scaled) {
        printf("scaled %.5f CPU seconds\n", (double)(middle-start)/CLOCKS_PER_SEC);
        return 0;
    }
    ordinary();
    printf("normalized %.5f ordinary %.5f CPU seconds\n",
           (double)(middle-start)/CLOCKS_PER_SEC, (double)(clock()-middle)/CLOCKS_PER_SEC);
    return 0;
}
