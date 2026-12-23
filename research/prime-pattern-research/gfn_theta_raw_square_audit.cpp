// Independent q-adic traversal and a weighted count of perfect powers.
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <numeric>

using U = std::uint64_t;
constexpr U bottom = 2468413344, top = 2911999968;
constexpr U L = 1u << 22;

U halve(U value, U modulus) {
    return (value >> 1) + (value & 1) * ((modulus + 1) >> 1);
}

U iterate(U x, U modulus, int a) {
    for (int i = 0; i < a; ++i)
        x = (__uint128_t)x * x % modulus;
    return x;
}

void orbit(U k) {
    U q = 1 + 2 * L * k;
    U square = q * q;
    U residue = 0;
    for (U c = 3; iterate(residue, q, 22) != q - 1; ++c) {
        residue = 1;
        for (U j = 0; j < k; ++j)
            residue = residue * c % q;
    }
    U error = iterate(residue, square, 22) + 1;
    assert(error % q == 0);
    U correction = (error / q) * residue % q;
    for (int i = 0; i < 22; ++i)
        correction = halve(correction, q);
    U lifted = residue + correction * q;
    assert(iterate(lifted, square, 22) == square - 1);

    U step = iterate(lifted, square, 1);
    U a = step % q, b = step / q;
    U start = lifted;
    for (int i = 0; i < 48; ++i)
        start = halve(start, square);
    U r = start % q, s = start / q;
    for (U j = 0; j < L; ++j) {
        U d = r + q * s;
        assert(d < bottom || d > top);
        U product = r * a;
        s = (s * a + (r * b) % q + product / q) % q;
        r = product % q;
    }
    assert(r + q * s == start);
}

int main() {
    bool excluded[512] = {};
    for (U m = 3; m < 65536; m += 2) {
        U position = m - 1;
        for (int i = 0; i < 23; ++i)
            position = halve(position, m);
        for (U k = position; k < 512; k += m)
            excluded[k] = true;
    }
    int columns = 0;
    for (U k = 1; k < 512; ++k) {
        if (!excluded[k]) {
            orbit(k);
            ++columns;
        }
    }
    assert(columns == 44);
    std::printf("columns=%d roots_outside=%llu\n", columns,
                (unsigned long long)(columns * L));

    int counts[14] = {};
    for (U t = 5; t * t <= top; t += 2) {
        if (t % 3 == 0)
            continue;
        U product = t * t;
        for (int degree = 2; product <= top; ++degree, product *= t)
            counts[degree] += product >= bottom;
    }
    int excess = 0, powers = 0;
    for (int a = 13; a >= 2; --a) {
        int phi = 0;
        for (int j = 1; j < a; ++j)
            phi += std::gcd(a, j) == 1;
        excess += counts[a] * phi;
        for (int b = a + a; b <= 13; b += a)
            counts[a] -= counts[b];
        powers += counts[a];
        if (counts[a])
            std::printf("maximal_degree=%d count=%d\n", a, counts[a]);
    }
    assert(powers == 1451 && excess == 1488);
    std::printf("powers=%d excess=%d\n", powers, excess);
}
