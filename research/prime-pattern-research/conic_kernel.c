// Exclude N=p*y^2 with p <= 2^31 in the ordinary TF28 family.
#include <assert.h>
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

enum { N_BITS = 332192807, BOUND = 1u << 28, CAP = 257,
       ROOT = 46340, BLOCK = 1u << 16 };
static unsigned char marked[BLOCK], composite[ROOT+1];
static uint32_t primes[ROOT], offsets[ROOT], count, small;
static int8_t symbol[CAP][CAP+1];
static uint32_t step[CAP], passed[CAP];

static uint32_t power(uint64_t x, uint32_t n, uint32_t p) {
    uint64_t result = 1;
    for (; n; n >>= 1) {
        if (n & 1) result = result*x % p;
        x = x*x % p;
    }
    return (uint32_t)result;
}

static void initialize(void) {
    for (uint32_t q = 2; q <= ROOT; ++q) {
        if (composite[q]) continue;
        for (uint32_t j = q*q; j <= ROOT; j += q) composite[j] = 1;
        if (q < 5) continue;
        // q^2 = 1 mod 24. Thus ((7q mod 24)*q - 7)/24 is a
        // residue of indices i for which q divides 24i+7.
        primes[count] = q;
        offsets[count] = ((7*q % 24)*q-7)/24;
        assert((24*offsets[count]+7) % q == 0);
        if (q <= CAP) {
            step[count] = power(2, N_BITS, q);
            for (uint32_t x = 1; x < q; ++x) symbol[count][x] = -1;
            for (uint32_t x = 1; x < q; ++x) symbol[count][x*x % q] = 1;
            for (uint32_t x = 0; x < q; ++x)
                assert(power(x, (q-1)/2, q) == (symbol[count][x]+q) % q);
            ++small;
        }
        ++count;
    }
}

static inline uint32_t reduce(uint64_t z, uint32_t p, uint32_t neg_inv) {
    // Montgomery reduction with R=2^32. Both z<p^2 and p<R/2.
    uint32_t multiplier = (uint32_t)z*neg_inv;
    uint32_t value = (uint32_t)((z+(uint64_t)multiplier*p) >> 32);
    return value >= p ? value-p : value;
}

static uint32_t unique_index(uint32_t p) {
    uint32_t inv = 1;
    for (int i = 0; i < 5; ++i) inv *= 2-p*inv;
    assert(inv*p == 1);
    // Start at the first five exponent bits, holding R*2^(-prefix).
    uint32_t value = 1u << (32-(N_BITS >> 24));
    for (int bit = 23; bit >= 0; --bit) {
        value = reduce((uint64_t)value*value, p, -inv);
        if ((N_BITS >> bit) & 1) value = (value+(value & 1)*p) >> 1;
    }
    value = reduce(value, p, -inv);
    assert(value && value < p);
    assert((uint64_t)value*power(2, N_BITS, p) % p == 1);
    return value;
}

int main(void) {
    initialize();
    uint32_t total = 0, in_range = 0, eligible = 0;
    uint64_t sum = 0, sum_k = 0;
    const uint32_t end = ((1u << 31)-7)/24+1;
    for (uint32_t lo = (BOUND-7)/24+1; lo < end; lo += BLOCK) {
        uint32_t size = end-lo < BLOCK ? end-lo : BLOCK;
        memset(marked, 0, size);
        for (uint32_t j = 0; j < count; ++j) {
            uint32_t q = primes[j];
            if (q*q > 24*(lo+size-1)+7) break;
            uint32_t start = (offsets[j]+q-lo % q) % q;
            for (uint32_t i = start; i < size; i += q) marked[i] = 1;
        }
        for (uint32_t i = 0; i < size; ++i) {
            if (marked[i]) continue;
            uint32_t p = 24*(lo+i)+7;
            ++total;
            sum += p;
            uint32_t k = unique_index(p);
            if (k > BOUND) continue;
            ++in_range;
            if (k % 3 != 1) continue;
            ++eligible;
            sum_k += k;
            for (uint32_t j = 0; j < small; ++j) {
                uint32_t q = primes[j];
                uint32_t residue = (k % q*step[j]+q-1) % q;
                if (!residue || symbol[j][p % q] != symbol[j][residue]) break;
                ++passed[j];
            }
        }
    }
    printf("primes %u sum %" PRIu64 " in range %u eligible %u sum k %" PRIu64 "\n",
           total, sum, in_range, eligible, sum_k);
    for (uint32_t j = 0; j < small; ++j) {
        printf("through %u: %u\n", primes[j], passed[j]);
        if (passed[j] == 0) break;
    }
    return 0;
}

