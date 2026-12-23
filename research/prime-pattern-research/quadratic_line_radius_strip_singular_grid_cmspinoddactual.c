/* One synchronized row on the two projective local shells, in lattice order. */
#include <assert.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

enum { Q = 7*17, STEP = 8*Q, MAX_P = 1048589, WORDS = 2*MAX_P/STEP/64+1 };
enum { HEIGHT = 28, WIDTH = 136, SIZE = HEIGHT*WIDTH };
typedef struct { int z, x, w; } Point;
typedef struct { uint64_t bits[WORDS]; } Series;

static Series left[3][Q*Q], right[3][Q*Q];
static int head[Q], next[Q*Q], image7[7*7*7], image17[17*17*17];
static uint64_t row[(SIZE+63)/64];

static int mod(int n, int q) {
    int r = n % q;
    return r < 0 ? r+q : r;
}

static int encode(Point v, int q) {
    return (mod(v.z, q)*q + mod(v.x, q))*q + mod(v.w, q);
}

static Point shell(int q, int *lookup, int ordinal) {
    int count = 0;
    Point result = {0};
    for (int i = 0; i < q*q*q; ++i)
        lookup[i] = -1;
    for (int a = 0; a < q; ++a)
    for (int b = 0; b < q; ++b)
    for (int c = 0; c < q; ++c) {
        Point basis = {a, b, c}, neg_basis = {-a, -b, -c};
        if (encode(basis, q) > encode(neg_basis, q))
            continue;
        Point v = {a+2*b+c, a-3*c, a+c};
        if ((2*v.z*v.z+v.x*v.x+5*v.w*v.w-2) % q)
            continue;
        Point opposite = {-v.z, -v.x, -v.w};
        lookup[encode(v, q)] = lookup[encode(opposite, q)] = count;
        if (count == ordinal)
            result = v;
        ++count;
    }
    assert(count == (q == 7 ? HEIGHT : WIDTH));
    return result;
}

static void toggle(Series *poly, int exponent) {
    poly->bits[exponent/64] ^= UINT64_C(1) << (exponent%64);
}

static int root(int n) {
    int r = 0;
    while ((r+1)*(r+1) <= n)
        ++r;
    return r;
}

static void pair_series(int p) {
    int h = p%4 == 3;
    int limit_a = root(p), limit_c = root(p/5);
    int limit_b = root(2*p), limit_d = root(2*p/5);
    for (int a = -limit_a; a <= limit_a; ++a)
    for (int c = -limit_c; c <= limit_c; ++c) {
        int n = 2*a*a+10*c*c;
        if (n > 2*p)
            continue;
        int sector = mod(a, 2);
        if (mod(a-c, 2) == 0) {
            if (sector == h)
                continue;
            sector = 2;
        }
        toggle(&left[sector][mod(a, Q)*Q+mod(c, Q)], n/STEP);
    }
    for (int b = -limit_b; b <= limit_b; ++b)
    for (int d = -limit_d; d <= limit_d; ++d) {
        int n = 2*p-b*b-5*d*d;
        if (n < 0 || (b-d)%2)
            continue;
        int cross = mod((b-d)/2, 2);
        if (b%2 == 0 && cross != h)
            continue;
        int sector = b%2 == 0 ? 0 : 1+cross;
        toggle(&right[sector][mod(b, Q)*Q+mod(d, Q)], n/STEP);
    }
    for (int i = 0; i < Q; ++i)
        head[i] = -1;
    for (int b = 0; b < Q; ++b)
    for (int d = 0; d < Q; ++d) {
        int r = mod(2*p-b*b-5*d*d, Q);
        int i = b*Q+d;
        next[i] = head[r];
        head[r] = i;
    }
}

static void push(Point v, int a, int c, int b, int d, int delta) {
    /* v is the input already divided by p. Half-angle denominators use 60 mod 119. */
    int z = v.z, x = delta ? -v.x : v.x, w = delta ? -v.w : v.w;
    int z0 = a*a+5*c*c-60*(b*b+5*d*d);
    int x0 = a*a-5*c*c+60*(-b*b+5*d*d);
    int w0 = a*a-5*c*c+60*(b*b-5*d*d);
    Point out = {
        z0*z + (5*c*d-a*b)*x + 5*(b*c+a*d)*w,
        (10*c*d+2*a*b)*z + x0*x + (5*b*d-10*a*c)*w,
        (2*b*c-2*a*d)*z + (b*d+2*a*c)*x + w0*w,
    };
    int i = image7[encode(out, 7)], j = image17[encode(out, 17)];
    assert(i >= 0 && j >= 0);
    int bit = WIDTH*i+j;
    row[bit/64] ^= UINT64_C(1) << (bit%64);
}

static int compute(int p, Point v) {
    int h = p%4 == 3;
    const int sectors[4][3] = {{0, 0, 1-h}, {1, 0, h}, {2, 1, h}, {2, 2, 1-h}};
    int odd = 0, words = 2*p/STEP/64+1;
    for (int a = 0; a < Q; ++a)
    for (int c = 0; c < Q; ++c) {
        int i = a*Q+c;
        if (i > mod(-a, Q)*Q+mod(-c, Q))
            continue;
        int residue = (2*a*a+10*c*c) % Q;
        for (int s = 0; s < 4; ++s) {
            const Series *u = &left[sectors[s][0]][i];
            for (int j = head[residue]; j >= 0; j = next[j]) {
                int b = j/Q, d = j%Q;
                if (i == 0 && j > mod(-b, Q)*Q+mod(-d, Q))
                    continue;
                const Series *t = &right[sectors[s][1]][j];
                uint64_t dot = 0;
                for (int k = 0; k < words; ++k)
                    dot ^= u->bits[k] & t->bits[k];
                if (__builtin_parityll(dot)) {
                    ++odd;
                    push(v, a, c, b, d, sectors[s][2]);
                }
            }
        }
    }
    return odd;
}

static int crt(int a, int b, int inv) {
    return mod((85*a+35*b)*inv, Q);
}

int main(int argc, char **argv) {
    assert(argc == 3);
    int p = atoi(argv[1]), j = atoi(argv[2]);
    assert(p > 2 && p <= MAX_P && p%2 && p%5 && p%7 && p%17 && j >= 0 && j < SIZE);
    for (int d = 2; d*d <= p; ++d)
        assert(p%d);
    int inv = 1;
    while (p*inv % Q != 1)
        ++inv;
    Point u = shell(7, image7, j/WIDTH), w = shell(17, image17, j%WIDTH);
    Point v = {crt(u.z, w.z, inv), crt(u.x, w.x, inv), crt(u.w, w.w, inv)};
    pair_series(p);
    int odd = compute(p, v);
    assert(odd%2 == 0);
    printf("%d ", odd);
    for (int k = (SIZE-1)/64; k >= 0; --k)
        printf("%016llx", (unsigned long long)row[k]);
    putchar('\n');
    return 0;
}
