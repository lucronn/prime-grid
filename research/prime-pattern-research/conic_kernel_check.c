// Independent prime counts and sums in the eight unit classes modulo 24.
#include <assert.h>
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

enum { CLASSES = 8 };
static const uint32_t residues[CLASSES] = {1, 5, 7, 11, 13, 17, 19, 23};

typedef struct {
    uint64_t count;
    uint64_t sum;
} Tally;

typedef struct {
    uint32_t bound;
    Tally classes[CLASSES];
} Row;

static unsigned unit_index(uint32_t value) {
    for (unsigned i = 0; i < CLASSES; ++i)
        if (residues[i] == value % 24) return i;
    abort();
}

static Row prime_totals(uint32_t limit) {
    uint32_t root = 0;
    while ((uint64_t)(root + 1) * (root + 1) <= limit) ++root;

    // The distinct floor(limit/i), in increasing order, start with 1..root.
    // Products n = p*m need only the smaller bound floor(floor(limit/i)/p).
    const uint32_t last = root + limit / (root + 1);
    Row *rows = calloc(last + 1, sizeof(*rows));
    if (!rows) {
        perror("calloc");
        exit(EXIT_FAILURE);
    }
    for (uint32_t i = 1; i <= last; ++i) {
        uint32_t bound = i <= root ? i : limit / (last + 1 - i);
        rows[i].bound = bound;
        for (unsigned j = 0; j < CLASSES; ++j) {
            uint32_t first = residues[j] == 1 ? 25 : residues[j];
            if (bound < first) continue;
            uint64_t count = 1 + (bound - first) / 24;
            rows[i].classes[j] = (Tally){count, count * (first + 12 * (count - 1))};
        }
    }

    for (uint32_t p = 5; p <= root; p += 2) {
        if (p % 3 == 0) continue;
        unsigned index = unit_index(p);
        const Tally *before = rows[p - 1].classes;
        if (rows[p].classes[index].count == before[index].count) continue;

        unsigned product_class[CLASSES];
        for (unsigned j = 0; j < CLASSES; ++j)
            product_class[j] = unit_index(p * residues[j]);

        // Remove exactly p*m with least prime factor p and m >= p.
        // Descending bounds ensure every source row still includes such m.
        for (uint32_t i = last; rows[i].bound >= p * p; --i) {
            uint32_t quotient = rows[i].bound / p;
            uint32_t source = quotient <= root ? quotient : last + 1 - limit / quotient;
            for (unsigned j = 0; j < CLASSES; ++j) {
                Tally factors = rows[source].classes[j];
                Tally *dest = &rows[i].classes[product_class[j]];
                dest->count -= factors.count - before[j].count;
                dest->sum -= p * (factors.sum - before[j].sum);
            }
        }
    }
    Row result = rows[last];
    free(rows);
    return result;
}

static void check_small_bounds(void) {
    Tally trial[CLASSES] = {0};
    unsigned checks = 0;
    for (uint32_t n = 1; n <= 65537; ++n) {
        uint32_t divisor = 2;
        while (divisor * divisor <= n && n % divisor != 0) ++divisor;
        if (n >= 5 && divisor * divisor > n) {
            Tally *entry = &trial[unit_index(n)];
            ++entry->count;
            entry->sum += n;
        }
        if (n > 256 && (n < 63000 || n > 63002) && n < 65535) continue;
        Row row = prime_totals(n);
        for (unsigned j = 0; j < CLASSES; ++j) {
            assert(row.classes[j].count == trial[j].count);
            assert(row.classes[j].sum == trial[j].sum);
        }
        ++checks;
    }
    printf("Trial division matched %u bounds in all eight classes.\n", checks);
}

int main(void) {
    check_small_bounds();
    unsigned index = unit_index(7);
    Tally low = prime_totals(1u << 28).classes[index];
    Tally high = prime_totals(1u << 31).classes[index];
    printf("p = 7 mod 24 through 2^28: count %" PRIu64 " sum %" PRIu64 "\n",
           low.count, low.sum);
    printf("p = 7 mod 24 through 2^31: count %" PRIu64 " sum %" PRIu64 "\n",
           high.count, high.sum);
    printf("p = 7 mod 24 in (2^28, 2^31]: count %" PRIu64 " sum %" PRIu64 "\n",
           high.count - low.count, high.sum - low.sum);
    return 0;
}
