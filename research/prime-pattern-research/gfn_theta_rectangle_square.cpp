// Join x and y modulo q and q^2 in one sorted pass.
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>

using U = std::uint64_t;
using Wide = __uint128_t;
constexpr int side = 2766;
static unsigned char hits[side * side];

bool odd_prime(U n) {
    for (U d = 3; d * d <= n; d += 2)
        if (n % d == 0)
            return false;
    return n >= 3 && (n & 1);
}

U mul(U a, U b, U modulus) {
    return Wide(a) * b % modulus;
}

U repeated_square(U x, int depth, U modulus) {
    for (int i = 0; i < depth; ++i)
        x = mul(x, x, modulus);
    return x;
}

U power(U x, U exponent, U modulus) {
    U result = 1;
    for (; exponent; exponent >>= 1) {
        if (exponent & 1)
            result = mul(result, x, modulus);
        x = mul(x, x, modulus);
    }
    return result;
}

struct Key {
    U residue, full;
    int index;
};

int compare(const void *x, const void *y) {
    U a = static_cast<const Key *>(x)->residue;
    U b = static_cast<const Key *>(y)->residue;
    return (a > b) - (a < b);
}

struct Counts {
    int first = 0, square = 0, control = 0, lost = 0;
};

void join(const U *xs, const U *ys, int n, U q, int depth, Counts &total) {
    U modulus = q * q;
    Key left[side], right[side];
    U powers[side], prefix[side + 1];
    prefix[0] = 1;
    for (int i = 0; i < n; ++i) {
        U key = repeated_square(xs[i] << 44, depth, modulus);
        left[i] = {key % q, key, i};
        powers[i] = repeated_square(ys[i], depth, modulus);
        prefix[i + 1] = mul(prefix[i], powers[i], modulus);
    }
    U inverse = power(prefix[n], modulus - q - 1, modulus);
    for (int i = n - 1; i >= 0; --i) {
        U key = modulus - mul(inverse, prefix[i], modulus);
        right[i] = {key % q, key, i};
        inverse = mul(inverse, powers[i], modulus);
    }
    assert(inverse == 1);
    std::qsort(left, n, sizeof(Key), compare);
    std::qsort(right, n, sizeof(Key), compare);
    int small[16][16] = {};
    int start = 0;
    for (int i = 0; i < n; ++i) {
        while (start < n && right[start].residue < left[i].residue)
            ++start;
        for (int j = start; j < n && right[j].residue == left[i].residue; ++j) {
            int x = left[i].index, y = right[j].index;
            U value = mul(left[i].full, powers[y], modulus);
            bool square = left[i].full == right[j].full;
            assert(value % q == q - 1 && square == (value == modulus - 1));
            ++total.first;
            total.square += square;
            total.control += x < 128 && y < 128;
            total.lost += j > start;
            if (n == 16) {
                assert(small[x][y] == 0);
                small[x][y] = 1 + square;
            } else {
                ++hits[x * side + y];
            }
        }
    }
    if (n == 16) {
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j) {
                U base = xs[i] * ys[j] << 44;
                U value = power(base, U(1) << depth, modulus);
                int count = (value % q == q - 1) + (value == modulus - 1);
                assert(small[i][j] == count);
            }
    }
}

int main() {
    U xs[side], ys[side];
    for (int i = 0; i < 16; ++i)
        xs[i] = ys[i] = i + 1;
    Counts small;
    join(xs, ys, 16, 17, 2, small);
    join(xs, ys, 16, 41, 2, small);
    join(xs, ys, 16, 97, 3, small);
    join(xs, ys, 16, 193, 4, small);
    assert(small.square && small.lost);
    std::printf("small first=%d square=%d lost=%d\n", small.first, small.square, small.lost);

    int nx = 0, ny = 0;
    for (U x = 409237; x <= 444557; x += 2) {
        if (odd_prime(x)) {
            assert(nx < side);
            xs[nx++] = x;
        }
    }
    for (U y = 96509; y <= 104803; y += 2) {
        if (y % 3) {
            assert(ny < side);
            ys[ny++] = y;
        }
    }
    assert(nx == side && ny == side);
    Counts total;
    int columns = 0;
    for (U k = 1; k < 512; ++k) {
        U q = 1 + (k << 23);
        if (!odd_prime(q))
            continue;
        ++columns;
        join(xs, ys, side, q, 22, total);
    }
    int histogram[5] = {};
    for (unsigned char h : hits) {
        assert(h < 5);
        ++histogram[h];
    }
    std::printf("columns=%d first=%d square=%d control=%d lost=%d\n",
                columns, total.first, total.square, total.control, total.lost);
    std::printf("histogram=%d,%d,%d,%d,%d\n", histogram[0], histogram[1],
                histogram[2], histogram[3], histogram[4]);
    const int expected[] = {6664809, 923607, 59855, 2411, 74};
    for (int i = 0; i < 5; ++i)
        assert(histogram[i] == expected[i]);
    assert(columns == 44 && total.first == 1050846 && total.control == 2251);
    assert(!total.square);
}
