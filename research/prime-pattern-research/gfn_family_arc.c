// Exhaust the reduced fourth twists and their quadratic pullbacks.
// Build with clang -std=c11 -O2 gfn_family_arc.c -o arc-check
#include <assert.h>
#include <stdint.h>
#include <stdio.h>

#ifdef NDEBUG
#error Keep the checks enabled
#endif

enum { max_m = 512, max_q = max_m * max_m };
static unsigned char root[max_q + 1], square[max_q + 1];

static int prime(int q) {
    for (int d = 2; d*d <= q; ++d)
        if (q % d == 0) return 0;
    return 1;
}

// Compute the original expression by squaring, with no order or sign test.
static int build_table(int q, int n) {
    int first = 0, count = 0;
    for (int i = 0; i < q; ++i) square[i] = 0;
    for (int64_t z = 0; z < q; ++z) {
        int64_t w = z*z % q;
        square[w] = 1;
        w = 4*w*w % q;
        for (int j = 1; j < n; j *= 2) w = w*w % q;
        root[z] = (w == q-1);
        if (root[z]) {
            ++count;
            if (!first) first = (int)z;
        }
    }
    assert(count == 4*n && first > 0);
    return first;
}

static int hits(int q, int64_t a, int64_t b, int64_t c) {
    int count = 0;
    for (int64_t x = 0; x < q; ++x)
        count += root[((a*x+b)*x+c) % q];
    return count;
}

static void check(int n) {
    const int m = 4*n;
    const int64_t delta = 32039LL*32039 + 172LL*14825233;
    int fields = 0, total = 0, square_hits = 0;
    int low = 2*m, high = 0, low_q = 0, high_q = 0;
    int64_t inputs = 0;
    for (int q = 1+2*m; q <= m*m; q += 2*m) {
        if (!prime(q)) continue;
        ++fields;
        inputs += q;
        int z0 = build_table(q, n);
        assert(43 % q && delta % q);
        int h = hits(q, q-43, 32039, 14825233);
        total += h;
        if (h < low) {
            low = h;
            low_q = q;
        }
        if (h > high) {
            high = h;
            high_q = q;
        }

        // Square the Jacobi bound only when its left side is positive.
        int64_t error = h > m ? h-m : m-h;
        int64_t r = (q-1)/m;
        assert(error*error < q);
        int64_t left = r*error-2;
        if (left > 0) assert(left*left <= (r-2)*(r-2)*q);

        // Linear and constant reductions, then both square classes.
        assert(hits(q, q, 1, 1) == m);
        assert(hits(q, q, q, z0) == q);
        assert(hits(q, q, q, q) == 0);
        int nonsquare = 2;
        while (square[nonsquare]) ++nonsquare;
        int plus = hits(q, 1, 0, q);
        int minus = hits(q, nonsquare, 0, q);
        assert((plus == 2*m && minus == 0) || (plus == 0 && minus == 2*m));
        if (plus) ++square_hits;
    }
    printf("%d %d %d %lld %d %d@%d %d@%d %d %d\n",
           n, m, fields, (long long)inputs, total, low, low_q, high, high_q,
           square_hits, fields-square_hits);
}

int main(void) {
    puts("N m fields inputs roots min@q max@q square-hits square-misses");
    for (int n = 16; n <= max_m/4; n *= 2) check(n);
}
