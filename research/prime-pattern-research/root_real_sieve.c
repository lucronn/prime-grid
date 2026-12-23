// Count possible short Pell parameters for all 96 auxiliary fields together.
#include <assert.h>
#include <stdint.h>
#include <stdio.h>
#include <time.h>

typedef __uint128_t mask;
enum { AUX = 96, LAST = 2591, CHUNK = 32768, LIMIT = 1 << 22 };
static unsigned fields[AUX];
static unsigned char square[AUX][LAST];
static unsigned char composite[(LIMIT >> 1) + 1];
static mask allowed[2][CHUNK];
static unsigned remaining[CHUNK];

static mask split(unsigned p, int positive) {
    // Reciprocity: (-Q/p) = (p/Q), (Q/p) = (-1/p)(p/Q).
    mask result = 0;
    int flip = positive && p % 4 == 3;
    for (int i = 0; i < AUX; ++i) {
        unsigned r = p % fields[i];
        if (r != 0 && (square[i][r] ^ flip)) result |= (mask)1 << i;
    }
    return result;
}

static unsigned population(mask value) {
    return __builtin_popcountll((uint64_t)value) + __builtin_popcountll((uint64_t)(value >> 64));
}

static void initialize(void) {
    for (unsigned p = 3; p*p <= LIMIT; p += 2) {
        if (composite[p >> 1]) continue;
        for (unsigned j = p*p; j <= LIMIT; j += 2*p) composite[j >> 1] = 1;
    }
    unsigned count = 0;
    for (unsigned q = 7; q <= LAST; q += 8) {
        if (composite[q >> 1]) continue;
        assert(count < AUX);
        fields[count] = q;
        for (unsigned x = 1; x < q; ++x) square[count][x*x % q] = 1;
        ++count;
    }
    assert(count == AUX && fields[AUX-1] == LAST);
}

int main(void) {
    clock_t start = clock();
    initialize();
    mask all = ((mask)1 << AUX) - 1;
    mask positive_thirds = split(3, 0);  // Q = 2 (mod 3) when 3 does not divide t.
    unsigned totals[2] = {0};
    for (unsigned base = 0; base < LIMIT; base += CHUNK) {
        for (unsigned i = 0; i < CHUNK; ++i) {
            unsigned t = base+i+1;
            remaining[i] = t >> __builtin_ctz(t);
            allowed[0][i] = t % 4 == 0 ? all : 0;
            allowed[1][i] = 0;
            if (t > 1 && (t & 1)) {
                uint64_t r = (uint64_t)t*t-1;
                int v = __builtin_ctzll(r);
                if (!(v & 1) && ((r >> v) & 7) == 1)
                    allowed[1][i] = t % 3 == 0 ? all : positive_thirds;
            }
        }
        for (unsigned p = 3; p*p <= base+CHUNK; p += 2) {
            if (composite[p >> 1]) continue;
            mask negative = split(p, 0), positive = split(p, 1);
            for (unsigned i = p-1-base%p; i < CHUNK; i += p) {
                allowed[0][i] &= negative;
                allowed[1][i] &= positive;
                do {
                    remaining[i] /= p;
                } while (remaining[i] % p == 0);
            }
        }
        for (unsigned i = 0; i < CHUNK; ++i) {
            unsigned t = base+i+1;
            for (int sign = 0; sign < 2; ++sign) {
                mask viable = allowed[sign][i];
                if (!viable) continue;
                if (remaining[i] > 1) {
                    assert(!composite[remaining[i] >> 1]);
                    viable &= split(remaining[i], sign);
                }
                totals[sign] += population(viable);
            }
            if (t >= 4096 && !(t & (t-1)))
                printf("%u %u %u\n", __builtin_ctz(t), totals[1], totals[0]);
        }
    }
    fprintf(stderr, "CPU seconds %.6f\n", (double)(clock()-start)/CLOCKS_PER_SEC);
    return 0;
}
