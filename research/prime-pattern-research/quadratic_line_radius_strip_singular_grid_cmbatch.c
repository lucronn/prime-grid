// Reduce one sparse multiplier modulo many active sieve primes.
#include <assert.h>
#include <gmp.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

enum { BATCH = 65536, SPAN = 1 << 22, LEAF = 32, NODES = 4*BATCH/LEAF };
static unsigned char composite[SPAN], small[1 << 22];
static unsigned long primes[BATCH], residues[BATCH];
static mpz_t products[NODES];

static void select_primes(int bits) {
    uint64_t end = UINT64_C(1) << bits;
    uint64_t start = end-SPAN;
    memset(composite, 0, sizeof(composite));
    for (uint64_t p = 3; p*p < end; p += 2) {
        if (small[p]) continue;
        uint64_t multiple = (start+p-1)/p*p;
        if (multiple < p*p) multiple = p*p;
        for (uint64_t j = multiple; j < end; j += p)
            composite[j-start] = 1;
    }
    int count = 0;
    for (uint64_t j = 1; j < SPAN && count < BATCH; j += 2)
        if (!composite[j] && (j%8 == 1 || j%8 == 7))
            primes[count++] = start+j;
    assert(count == BATCH);
}

static void build(int node, int lo, int hi) {
    assert(node < NODES);
    mpz_init_set_ui(products[node], 1);
    if (hi-lo <= LEAF) {
        for (int j = lo; j < hi; ++j)
            mpz_mul_ui(products[node], products[node], primes[j]);
        return;
    }
    int mid = (lo+hi)/2;
    build(2*node, lo, mid);
    build(2*node+1, mid, hi);
    mpz_mul(products[node], products[2*node], products[2*node+1]);
}

static void split(int node, int lo, int hi, const mpz_t value) {
    mpz_t remainder;
    mpz_init(remainder);
    mpz_mod(remainder, value, products[node]);
    mpz_clear(products[node]);
    if (hi-lo <= LEAF) {
        for (int j = lo; j < hi; ++j)
            residues[j] = mpz_fdiv_ui(remainder, primes[j]);
    } else {
        int mid = (lo+hi)/2;
        split(2*node, lo, mid, remainder);
        split(2*node+1, mid, hi, remainder);
    }
    mpz_clear(remainder);
}

static void measure(int bits, int width, int count, gmp_randstate_t random) {
    mpz_t value;
    mpz_init(value);
    mpz_urandomb(value, random, width-75);
    mpz_mul_ui(value, value, 90);
    mpz_add_ui(value, value, 27);
    clock_t start = clock();
    build(1, 0, count);
    split(1, 0, count, value);
    double cpu = (double)(clock()-start)/CLOCKS_PER_SEC;
    int checks = 0;
    for (int i = 0; i <= 32; ++i) {
        int j = (count-1)*i/32;
        assert(mpz_fdiv_ui(value, primes[j]) == residues[j]);
        ++checks;
    }
    printf("TF%d W=%d n=%d direct=%d %.6f CPU seconds %.4f us/prime\n",
           bits, width, count, checks, cpu, 1e6*cpu/count);
    mpz_clear(value);
}

int main(void) {
    assert(sizeof(unsigned long) >= 8);
    for (unsigned p = 3; p*p < sizeof(small); p += 2)
        if (!small[p])
            for (unsigned j = p*p; j < sizeof(small); j += 2*p)
                small[j] = 1;
    gmp_randstate_t random;
    gmp_randinit_mt(random);
    gmp_randseed_ui(random, 20261219);
    printf("GMP %s\n", gmp_version);
    select_primes(36);
    measure(36, 3200000, BATCH, random);
    measure(36, 7000000, BATCH-137, random);
    select_primes(40);
    measure(40, 2098176, BATCH, random);
    measure(40, 3200000, BATCH-71, random);
    select_primes(43);
    measure(43, 1049600, BATCH, random);
    measure(43, 525312, BATCH-1, random);
    gmp_randclear(random);
    return 0;
}
