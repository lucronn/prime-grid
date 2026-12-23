// Audit the small prime kernel obstruction by continued fractions.
#include <cassert>
#include <cstdint>
#include <cstdio>

using U = std::uint64_t;

bool odd_prime(U n) {
    if (n < 3 || n % 2 == 0)
        return false;
    for (U d = 3; d * d <= n; d += 2)
        if (n % d == 0)
            return false;
    return true;
}

struct Period {
    U length, numerator, denominator;
};

Period period(U q) {
    U root = 1;
    while ((root + 1) * (root + 1) <= q)
        ++root;
    U a = root, m = 0, d = 1;
    U x0 = 0, x1 = 1, y0 = 1, y1 = 0;
    U n = 0;
    do {
        // Unsigned wrap implements the calculation in Z/2^64.
        U x = a * x1 + x0, y = a * y1 + y0;
        x0 = x1;
        y0 = y1;
        x1 = x;
        y1 = y;
        m = d * a - m;
        assert(m <= root && (q - m * m) % d == 0);
        d = (q - m * m) / d;
        a = (root + m) / d;
        ++n;
    } while (d != 1);
    assert(m == root && a == 2 * root);
    assert(x1 * x1 - q * y1 * y1 == (n % 2 ? U(-1) : U(1)));
    return {n, x1, y1};
}

int valuation(U n) {
    assert(n);
    return __builtin_ctzll(n);
}

int check(U q, Period unit) {
    assert(unit.length % 2 == 1);
    int depth = valuation(unit.numerator);
    U x = 1, y = 0;
    for (int n = 1; n <= 15; ++n) {
        U next = x * unit.numerator + q * y * unit.denominator;
        y = x * unit.denominator + y * unit.numerator;
        x = next;
        if (n % 2 == 1)
            assert(valuation(x) == depth);
    }
    return depth;
}

int main() {
    const U design[] = {17, 41, 73, 89, 97};
    int kernels = 0, wrong = 0;
    for (U q : design) {
        int depth = check(q, period(q));
        U y = 1;
        for (U x = 8; x <= 65536; x += 8) {
            U n = x * x + 1;
            while (q * y * y < n)
                ++y;
            if (n == q * y * y) {
                assert(depth == valuation(x));
                ++kernels;
            }
            if (n % (q * q) == 0 && odd_prime(n / (q * q)) &&
                n / (q * q) != q && valuation(x) > depth) {
                if (wrong == 0)
                    std::printf("first squared exception X=%llu q=%llu core=%llu\n",
                                (unsigned long long)x, (unsigned long long)q,
                                (unsigned long long)(n / (q * q)));
                ++wrong;
            }
        }
    }
    assert(kernels && wrong);
    std::printf("small kernels=%d squared exceptions=%d\n", kernels, wrong);

    int columns = 0, histogram[64] = {};
    U total = 0, longest = 0;
    for (U k = 1; k < 512; ++k) {
        U q = 1 + (k << 23);
        if (!odd_prime(q))
            continue;
        Period unit = period(q);
        ++columns;
        ++histogram[check(q, unit)];
        total += unit.length;
        if (unit.length > longest)
            longest = unit.length;
    }
    assert(columns == 44);
    std::printf("columns=%d total=%llu longest=%llu\n", columns,
                (unsigned long long)total, (unsigned long long)longest);
    for (int h = 0; h < 64; ++h)
        if (histogram[h])
            std::printf("depth=%d count=%d\n", h, histogram[h]);
}
