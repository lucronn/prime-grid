// Exact shift-44 census using fused residues and a right-axis counting sort.
#include <algorithm>
#include <array>
#include <cassert>
#include <cfenv>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <numeric>

using U = std::uint64_t;
using I = std::int64_t;
constexpr int side = 2766;
constexpr int bins = 4096;
constexpr U step = U(1) << 23;
using Axis = std::array<int, side>;

bool trial_prime(U n) {
    if (n < 3 || !(n & 1))
        return n == 2;
    for (U d = 3; d * d <= n; d += 2)
        if (n % d == 0)
            return false;
    return true;
}

U power(U a, U exponent, U q) {
    U value = 1;
    for (; exponent; exponent >>= 1) {
        if (exponent & 1)
            value = __uint128_t(value) * a % q;
        a = __uint128_t(a) * a % q;
    }
    return value;
}

struct Certificates {
    bool squares[98][98]{};
    int primes[25], count = 0;

    Certificates() {
        for (int p = 3; p <= 97; p += 2) {
            if (!trial_prime(p))
                continue;
            primes[count++] = p;
            for (int i = 1; i < p; ++i)
                squares[p][i * i % p] = true;
        }
    }

    bool prime(U q) const {
        int witness = 0;
        for (int i = 0; i < count; ++i) {
            int p = primes[i];
            int rem = q % p;
            if (!rem)
                return false;
            if (!witness && !squares[p][rem])
                witness = p;
        }
        if (!witness)
            return trial_prime(q);
        return power(witness, (q - 1) / 2, q) == q - 1;
    }
};

struct Field {
    double modulus, reciprocal;

    double product(double a, double b) const {
        double high = a * b;
        double quotient = std::nearbyint(high * reciprocal);
        double low = std::fma(a, b, -high);
        return std::fma(-quotient, modulus, high) + low;
    }

    U positive(double a) const {
        return U(a < 0 ? a + modulus : a);
    }
};

struct Lift {
    I low, high;
};

Lift lift(__uint128_t base, U q, Field field, int depth) {
    double a = U(base % q);
    double b = U((base / q) % q);
    for (int i = 0; i < depth; ++i) {
        double rounded = a * a;
        double carry = std::nearbyint(rounded * field.reciprocal);
        double remainder = std::fma(-carry, field.modulus, rounded) + std::fma(a, a, -rounded);
        b = carry + 2 * field.product(a, b);
        a = remainder;
    }
    return {I(a), I(b)};
}

void test_lift() {
    constexpr I q = 17;
    int matches = 0, squares = 0;
    for (I base = 1; base < q * q; ++base) {
        Lift value = lift(base, q, {q, 1.0 / q}, 3);
        I exact = power(base, 8, q * q);
        assert((value.low + q * value.high - exact) % (q * q) == 0);
        if (value.low == -1) {
            ++matches;
            squares += value.high % q == 0;
        }
    }
    assert(matches == 136 && squares == 8);
}

struct Census {
    Axis x, y, rows, columns;
    unsigned char live[side * side];
    int hits = 0, first = 0, moduli = 0, squares = 0;
    int over_x = side, over_y = side;

    Census() {
        int n = 0;
        for (int a = 409237; a <= 444557; ++a)
            if (trial_prime(a))
                x.at(n++) = a;
        assert(n == side);
        n = 0;
        for (int a = 96509; a <= 104803; ++a)
            if (std::gcd(a, 6) == 1)
                y.at(n++) = a;
        assert(n == side);
        rows.fill(side);
        columns.fill(side);
        std::fill_n(live, side * side, 1);
    }

    void join(U q) {
        ++moduli;
        bool check_x = over_x > 0, check_y = over_y > 0;
        Field field{double(q), 1.0 / double(q)};
        double values[2 * side], prefix[side + 1];
        for (int i = 0; i < side; ++i) {
            values[i] = (U(x[i]) << 44) % q;
            values[side + i] = y[i];
        }
        for (int squaring = 0; squaring < 22; ++squaring)
            for (double &v : values)
                v = field.product(v, v);

        prefix[0] = 1;
        for (int j = 0; j < side; ++j)
            prefix[j + 1] = field.product(prefix[j], values[side + j]);
        double inverse = power(field.positive(prefix[side]), q - 2, q);
        U right[side], sorted[side];
        int start[bins + 1]{};
        for (int j = side - 1; j >= 0; --j) {
            right[j] = field.positive(-field.product(inverse, prefix[j]));
            ++start[right[j] % bins];
            inverse = field.product(inverse, values[side + j]);
        }
        assert(field.positive(inverse) == 1);

        // Cumulative ends become starts after the reverse counting sort.
        for (int h = 1; h <= bins; ++h)
            start[h] += start[h - 1];
        for (int j = side - 1; j >= 0; --j)
            sorted[--start[right[j] % bins]] = (right[j] << 12) | j;
        for (int i = 0; i < side; ++i) {
            U key = field.positive(values[i]);
            int h = key % bins;
            for (int pos = start[h]; pos < start[h + 1]; ++pos) {
                if ((sorted[pos] >> 12) != key)
                    continue;
                ++hits;
                int j = sorted[pos] & 4095;
                Lift value = lift((__uint128_t(x[i]) * y[j]) << 44, q, field, 22);
                assert(value.low == -1);
                squares += value.high % I(q) == 0;
                auto &cell = live[i * side + j];
                if (cell) {
                    cell = 0;
                    ++first;
                    over_x -= --rows[i] == 2048;
                    over_y -= --columns[j] == 2048;
                }
            }
        }
        if (check_x && !over_x)
            std::fprintf(stderr, "All x rows fit at q=%llu ordinal=%d live=%d\n",
                         static_cast<unsigned long long>(q), moduli, side * side - first);
        if (check_y && !over_y)
            std::fprintf(stderr, "All y columns fit at q=%llu ordinal=%d live=%d\n",
                         static_cast<unsigned long long>(q), moduli, side * side - first);
    }

    void report(int bits) const {
        std::printf("%d %d %d %d %d", bits, moduli, hits, first, side * side - first);
        for (const Axis *axis : {&rows, &columns}) {
            int over = 0, excess = 0;
            for (int n : *axis) {
                over += n > 2048;
                excess += std::max(0, n - 2048);
            }
            auto range = std::minmax_element(axis->begin(), axis->end());
            assert(over == (axis == &rows ? over_x : over_y));
            assert(std::accumulate(axis->begin(), axis->end(), 0) == side * side - first);
            std::printf(" %d %d %d %d", *range.first, *range.second, over, excess);
        }
        std::putchar('\n');
        if (std::fwrite(live, 1, sizeof live, stdout) != sizeof live)
            std::abort();
    }
};

int main() {
    assert(std::fegetround() == FE_TONEAREST);
    test_lift();
    static Census board;
    Certificates certificates;
    U q = step + 1;
    for (int bits : {32, 36, 38, 39, 40}) {
        for (; q < (U(1) << bits); q += step)
            if (certificates.prime(q))
                board.join(q);
        board.report(bits);
    }
    std::fprintf(stderr, "%d lifts, %d square strikes\n", board.hits, board.squares);
    assert(board.moduli == 9748 && board.hits == 2669843 && !board.squares);
}
