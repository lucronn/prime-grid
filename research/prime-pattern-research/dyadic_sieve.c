// Exact supply and Lucas witness coverage for the pure binary progression.
#include <assert.h>
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#ifndef SIEVE_BITS
#define SIEVE_BITS 27
#endif
_Static_assert(SIEVE_BITS == 27 || SIEVE_BITS == 28, "supported census sizes");
enum { EXPONENT = 332192807, BITS = SIEVE_BITS, LIMIT = 1u << BITS, LAST_BASE = 257 };
static uint64_t composite[2 * LIMIT / 128]; // Odd trial moduli and optional upper band.
static uint64_t removed[LIMIT / 64];    // Bit k-1 corresponds to k.
static uint16_t bases[LAST_BASE];
static int8_t signs[LAST_BASE][LAST_BASE];
static uint32_t base_count;

static void set_bit(uint64_t *map, uint32_t index) {
    map[index >> 6] |= UINT64_C(1) << (index & 63);
}

static int get_bit(const uint64_t *map, uint32_t index) {
    return (int)((map[index >> 6] >> (index & 63)) & 1);
}

static uint32_t inverse_step(uint32_t p) {
    // Left-to-right exponentiation of the inverse of two.
    uint64_t result = 1;
    for (uint32_t bit = 1u << 28; bit; bit >>= 1) {
        result = result * result % p;
        if (EXPONENT & bit) {
            result = (result + (result & 1) * p) >> 1;
        }
    }
    return (uint32_t)result;
}

static uint32_t forward_step(uint32_t p) {
    uint64_t power = 2, result = 1;
    for (uint32_t n = EXPONENT; n; n >>= 1) {
        if (n & 1) result = result * power % p;
        power = power * power % p;
    }
    return (uint32_t)result;
}

static void add_base(uint32_t p, uint32_t step) {
    // Reciprocity gives (p/N) = ((1-k*2^n)/p) for N = -1 mod 4.
    int8_t character[LAST_BASE] = {0};
    for (uint32_t j = 1; j < p; ++j) character[j] = -1;
    for (uint32_t j = 1; j < p; ++j) character[j*j % p] = 1;
    for (uint32_t k = 0; k < p; ++k)
        signs[base_count][k] = character[(p+1-(k*step % p)) % p];
    bases[base_count++] = (uint16_t)p;
}

static uint32_t count_survivors(void) {
    uint32_t total = LIMIT;
    for (uint32_t i = 0; i < LIMIT / 64; ++i)
        total -= (uint32_t)__builtin_popcountll(removed[i]);
    return total;
}

static void trial_division(uint32_t end) {
    uint32_t count = 1; // Include two in pi(x).
    uint64_t sum = 2;
    for (uint32_t p = 3; p < LIMIT; p += 2) {
        if (get_bit(composite, p >> 1)) continue;
        ++count;
        sum += p;
        if ((uint64_t)p*p < end) {
            for (uint32_t j = p*p; j < end; j += 2*p)
                set_bit(composite, j >> 1);
        }
        uint32_t first = inverse_step(p), step = forward_step(p);
        assert(first > 0 && first < p && (uint64_t)first * step % p == 1);
        for (uint32_t k = first; k <= LIMIT; k += p)
            set_bit(removed, k-1);
        if (p <= LAST_BASE) add_base(p, step);
    }
    printf("primes %u sum %" PRIu64 " TF%d %u\n", count, sum, BITS, count_survivors());
}

static int is_prime(uint32_t n) {
    for (uint32_t p = 2; p*p <= n; ++p)
        if (n % p == 0) return 0;
    return n > 1;
}

static void exclude_powers(void) {
    uint32_t surviving_special = 0, surviving_powers = 0, perfect = 0;
    // Mark each hit immediately so overlaps contribute only once.
    for (uint32_t v = 0; v <= BITS; ++v) {
        uint32_t k = 1u << v;
        if (is_prime(EXPONENT+v)) {
            printf("prime exponent %u k %u survived %d\n",
                   EXPONENT+v, k, !get_bit(removed, k-1));
            surviving_special += !get_bit(removed, k-1);
        } else {
            surviving_powers += !get_bit(removed, k-1);
        }
        set_bit(removed, k-1);
        for (uint32_t ell = 2; ell <= BITS; ++ell) {
            if ((EXPONENT+v) % ell || !is_prime(ell)) continue;
            for (uint32_t a = 3; ; a += 2) {
                uint64_t value = k;
                for (uint32_t j = 0; j < ell && value <= LIMIT; ++j) value *= a;
                if (value > LIMIT) break;
                perfect += !get_bit(removed, (uint32_t)value-1);
                set_bit(removed, (uint32_t)value-1);
            }
        }
    }
    printf("surviving pure composite exponents %u special %u other powers %u ordinary %u\n",
           surviving_powers, surviving_special, perfect, count_survivors());
}

static void witness_census(void) {
    uint32_t total = 0, absent = 0, largest = 0, above97 = 0;
    uint32_t first_base = 0, one_mod_three = 0, squares = 0;
    uint32_t inert_counts[2] = {0}, inert_largest = 0, inert_absent = 0;
    uint64_t inert_sum = 0;
    uint64_t checks = 0, sum = 0;
    for (uint32_t i = 0; i < LIMIT / 64; ++i) {
        uint64_t word = ~removed[i];
        while (word) {
            uint32_t k = 64*i + (uint32_t)__builtin_ctzll(word) + 1;
            word &= word-1;
            ++total;
            sum += k;
            one_mod_three += k % 3 == 1;
            uint32_t residue = k % 9;
            int inert = residue == 3 || residue == 6;
            if (inert) {
                ++inert_counts[residue / 3 - 1];
                inert_sum += k;
            }
            uint32_t j = 0;
            for (; j < base_count; ++j) {
                uint32_t p = bases[j];
                int sign = signs[j][k % p];
                assert(sign != 0);
                ++checks;
                if (sign < 0) {
                    first_base += p == 3;
                    if (inert && p > inert_largest) inert_largest = p;
                    if (p > largest) largest = p;
                    if (p > 97) ++above97;
                    break;
                }
            }
            if (j == base_count) ++absent;
            if (inert && j == base_count) ++inert_absent;
        }
    }
    assert(total == count_survivors());
    for (uint32_t s = 1; s*s <= LIMIT; ++s)
        squares += !get_bit(removed, s*s-1);
    assert(first_base == one_mod_three);
    printf("ordinary squares %u one mod three %u\n", squares, one_mod_three);
    printf("sum k %" PRIu64 " signs %" PRIu64 " largest %u above97 %u absent %u\n",
           sum, checks, largest, above97, absent);
    printf("k mod 9 at 3 and 6 %u %u sum k %" PRIu64 " largest %u absent %u\n",
           inert_counts[0], inert_counts[1], inert_sum, inert_largest, inert_absent);
}

static void masked_band(void) {
    uint32_t count = 0, eligible = 0, squares = 0;
    uint64_t sum = 0, sum_p = 0, sum_k = 0;
    for (uint32_t p = LIMIT+1; p < 2*LIMIT; p += 2) {
        if (get_bit(composite, p >> 1)) continue;
        ++count;
        sum += p;
        if (p % 4 != 3) continue;
        uint32_t k = inverse_step(p);
        if (k > LIMIT || get_bit(removed, k-1)) continue;
        uint64_t square = (uint64_t)p*p;
        uint64_t residue = k, power = 2;
        for (uint32_t n = EXPONENT; n; n >>= 1) {
            if (n & 1) residue = (uint64_t)((__uint128_t)residue*power % square);
            power = (uint64_t)((__uint128_t)power*power % square);
        }
        assert(residue % p == 1);
        if (residue == 1) {
            ++squares;
            continue;
        }
        ++eligible;
        sum_p += p;
        sum_k += k;
    }
    printf("band %u sum %" PRIu64 " rows %u squares %u sums %" PRIu64 " %" PRIu64 "\n",
           count, sum, eligible, squares, sum_p, sum_k);
}

int main(int argc, char **argv) {
    int band = argc == 2 && strcmp(argv[1], "--band") == 0;
    int inspect = argc > 2 && strcmp(argv[1], "--inspect") == 0;
    if (argc != 1 && !band && !inspect) return 2;
    clock_t start = clock();
    trial_division(band ? 2*LIMIT : LIMIT);
    clock_t sieved = clock();
    exclude_powers();
    witness_census();
    printf("sieve %.5f other %.5f CPU seconds\n",
           (double)(sieved-start)/CLOCKS_PER_SEC, (double)(clock()-sieved)/CLOCKS_PER_SEC);
    if (band) masked_band();
    for (int i = 2; inspect && i < argc; ++i) {
        char *end;
        unsigned long k = strtoul(argv[i], &end, 10);
        if (*end || k < 1 || k > LIMIT) return 2;
        printf("ordinary %lu %d\n", k, !get_bit(removed, (uint32_t)k-1));
    }
    return 0;
}
