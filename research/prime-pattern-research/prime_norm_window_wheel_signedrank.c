/* Direct consecutive-exponent sieve. Each output byte is one candidate:
   0 survives, 17 fails the common wheel, 19 fails only the extension. */
#include <assert.h>
#include <stdint.h>
#include <stdio.h>
#include <time.h>

enum { LIMIT = 1<<19, TOP = 453, LANES = 76, PROFILE = 12*1024, SAMPLE = 256 };
static unsigned char composite[LIMIT+1];
static int lane[2*TOP+1];

static int power(int base, int exponent, int p) {
    int value = 1;
    for (; exponent; exponent /= 2) {
        if (exponent % 2) value = (int64_t)value*base % p;
        base = (int64_t)base*base % p;
    }
    return value;
}

static void screen(int start, int width, int first, int last, int depth,
                   unsigned char marks[LANES][PROFILE]) {
    clock_t begin = clock();
    int count = 0;
    for (int p = first; p <= last; p += 2) {
        if (composite[p]) continue;
        ++count;
        int x = power(2, start, p), y = power((p+1)/2, start, p);
        assert((int64_t)x*y % p == 1);
        for (int j = 0; j < width; ++j) {
            // Divisibility is equivalent to u = -(2^r + 2^-r) mod p.
            int h = x+y;
            if (h >= p) h -= p;
            int u = -h;
            if (p <= 2*TOP) u = (TOP-h+p)%p-TOP;
            else if (u < -TOP) u += p;
            for (; u <= TOP; u += p) {
                int i = lane[u+TOP];
                if (i >= 0 && !marks[i][j]) marks[i][j] = depth;
            }
            x += x;
            if (x >= p) x -= p;
            y = (y+(y%2)*p)/2;
        }
    }
    fprintf(stderr, "start %d depth %d primes %d CPU %.6f\n", start, depth,
            count, (double)(clock()-begin)/CLOCKS_PER_SEC);
}

int main(void) {
    static unsigned char sample[LANES][PROFILE], profile[LANES][PROFILE];
    for (int i = 0; i <= 2*TOP; ++i) lane[i] = -1;
    for (int i = 0; i < LANES; ++i) {
        int a = 3+6*i;
        lane[TOP+(a <= 225 ? a : -a)] = i;
    }
    for (int p = 2; p*p <= LIMIT; ++p) {
        if (!composite[p])
            for (int j = p*p; j <= LIMIT; j += p) composite[j] = 1;
    }
    screen(166096404, PROFILE, 5, 1<<17, 17, profile);
    screen(64, SAMPLE, 5, 1<<17, 17, sample);
    screen(64, SAMPLE, (1<<17)+1, LIMIT, 19, sample);
    for (int i = 0; i < LANES; ++i) {
        if (fwrite(profile[i], 1, PROFILE, stdout) != PROFILE) return 1;
        if (fwrite(sample[i], 1, SAMPLE, stdout) != SAMPLE) return 1;
    }
    return 0;
}
