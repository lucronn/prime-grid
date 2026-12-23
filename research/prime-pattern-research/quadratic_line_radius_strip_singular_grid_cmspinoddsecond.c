/* Direct quaternion replay of joint row 3, using the alternate norm pairing. */
#include <assert.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

enum { LIMIT = 1048589, BINS = 2*LIMIT/5+1, WIDTH = 136, SIZE = 28*WIDTH };
typedef struct { int64_t a, i, j, k; } Quaternion;
typedef struct { uint16_t c, d; int previous; } Pair;
typedef struct {
    int q, rank[17*17*17];
    int x_scale, z_scale, w_scale, half, quarter;
    Quaternion input;
} Shell;

static int head[BINS];
static Pair pairs[BINS];
static unsigned char row[SIZE/4];

static Quaternion product(Quaternion x, Quaternion y) {
    return (Quaternion){
        x.a*y.a-2*x.i*y.i-5*x.j*y.j-10*x.k*y.k,
        x.a*y.i+x.i*y.a+5*(x.j*y.k-x.k*y.j),
        x.a*y.j+x.j*y.a+2*(x.k*y.i-x.i*y.k),
        x.a*y.k+x.k*y.a+x.i*y.j-x.j*y.i
    };
}

static int inverse(int n, int q) {
    for (int i = 1; i < q; ++i)
        if (n*i % q == 1)
            return i;
    abort();
}

static int code(int a, int b, int c, int q) {
    return (((a%q+q)%q)*q + (b%q+q)%q)*q + (c%q+q)%q;
}

static void configure(Shell *s, int q, int p, int ordinal) {
    s->q = q;
    s->x_scale = inverse(4*p, q);
    s->z_scale = inverse(8*p, q);
    s->w_scale = inverse(20*p, q);
    s->half = inverse(2, q);
    s->quarter = inverse(4, q);
    for (int t = 0; t < q*q*q; ++t)
        s->rank[t] = -1;
    int n = 0;
    for (int a = 0; a < q; ++a)
    for (int b = 0; b < q; ++b)
    for (int c = 0; c < q; ++c) {
        int u = code(a, b, c, q), v = code(-a, -b, -c, q);
        if (s->rank[u] >= 0)
            continue;
        int z = a+2*b+c, x = a-3*c, w = a+c;
        if ((2*z*z+x*x+5*w*w-2)%q)
            continue;
        if (n == ordinal)
            s->input = (Quaternion){0, 5*w, 2*z, x};
        s->rank[u] = s->rank[v] = n++;
    }
    assert(n == (q == 7 ? 28 : WIDTH));
}

static int image(const Shell *s, Quaternion r, Quaternion conjugate, int twist) {
    Quaternion v = s->input;
    if (twist) {
        v.i = -v.i;
        v.k = -v.k;
    }
    Quaternion out = product(product(r, v), conjugate);
    assert(out.a == 0);
    int q = s->q;
    int x = out.k*s->x_scale % q;
    int z = out.j*s->z_scale % q;
    int w = out.i*s->w_scale % q;
    int c = (w-x)*s->quarter, b = (z-w)*s->half;
    int position = s->rank[code(w-c, b, c, q)];
    assert(position >= 0);
    return position;
}

static int contribute(const Shell *s, const Shell *t, int a, int b, int c, int d) {
    int nonzero = (a != 0) | ((b != 0)<<1) | ((c != 0)<<2) | ((d != 0)<<3);
    int free_signs = nonzero & (nonzero-1);
    int count = 0;
    for (int mask = free_signs; ; mask = (mask-1)&free_signs) {
        Quaternion r = {mask&1 ? -2*a : 2*a, mask&2 ? -b : b,
                        mask&4 ? -2*c : 2*c, mask&8 ? -d : d};
        Quaternion conjugate = {r.a, -r.i, -r.j, -r.k};
        Quaternion root = {0, 5, 2, 1};
        Quaternion first = product(product(r, root), conjugate);
        assert(first.j%8 == 0 && first.k%4 == 0);
        int twist = (first.k/4-first.j/8)%4 != 0;
        int bit = WIDTH*image(s, r, conjugate, twist) + image(t, r, conjugate, twist);
        row[bit/4] ^= 1 << (bit%4);
        ++count;
        if (!mask)
            return count;
    }
}

int main(int argc, char **argv) {
    assert(argc == 2);
    int p = atoi(argv[1]);
    assert(p > 2 && p <= LIMIT && p%5 && p%7 && p%17);
    for (int d = 2; d*d <= p; ++d)
        assert(p%d);
    Shell s = {0}, t = {0};
    configure(&s, 7, p, 0);
    configure(&t, 17, p, 3);

    int used = 0, count = 0;
    for (int c = 0; 10*c*c <= 2*p; ++c)
    for (int d = 0; 5*(2*c*c+d*d) <= 2*p; ++d) {
        int bin = 2*c*c+d*d;
        ++used;
        assert(used < BINS);
        pairs[used] = (Pair){c, d, head[bin]};
        head[bin] = used;
    }
    for (int a = 0; a*a <= p; ++a)
    for (int b = 0; 2*a*a+b*b <= 2*p; ++b) {
        int n = 2*p-2*a*a-b*b;
        if (n%5)
            continue;
        for (int j = head[n/5]; j; j = pairs[j].previous)
            count += contribute(&s, &t, a, b, pairs[j].c, pairs[j].d);
    }
    assert(count == p+1);
    for (int i = SIZE/4-1; i >= 0; --i)
        printf("%x", row[i]);
    putchar('\n');
    return 0;
}
