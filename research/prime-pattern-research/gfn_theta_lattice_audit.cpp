// Independent lattice census, adapted from gfn_theta_row_audit.cpp.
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
constexpr U origin = 282601092121;
constexpr int bins = 4096;
constexpr U step = U(1) << 22;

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
    double low, high;
};

// Form a two-digit product modulo q^2, keeping the carry from low * low.
// Computing 2^80 and 5xy separately avoids constructing a 159-bit integer.
Lift multiply(Lift a, Lift b, Field field) {
    double rounded = a.low * b.low;
    double carry = std::nearbyint(rounded * field.reciprocal);
    double low = std::fma(-carry, field.modulus, rounded) + std::fma(a.low, b.low, -rounded);
    double high = carry + field.product(a.low, b.high) + field.product(b.low, a.high);
    return {low, high};
}

Lift split(__uint128_t a, U q) {
    return {double(a % q), double((a / q) % q)};
}

Lift lift(__uint128_t odd, U q, Field field, Lift shift, int depth) {
    Lift value = multiply(split(odd, q), shift, field);
    for (int i = 0; i < depth; ++i)
        value = multiply(value, value, field);
    return value;
}

void test_lift() {
    constexpr I q = 17;
    int matches = 0, squares = 0;
    Lift shift = split(__uint128_t(1) << 80, q);
    for (I xy = 1; xy < q * q; ++xy) {
        Lift value = lift(5 * xy, q, {q, 1.0 / q}, shift, 3);
        I exact = power(5 * xy * power(2, 80, q * q), 8, q * q);
        assert((I(value.low) + q * I(value.high) - exact) % (q * q) == 0);
        if (value.low == -1) {
            ++matches;
            squares += I(value.high) % q == 0;
        }
    }
    assert(matches == 136 && squares == 8);
}

template<int nx, int ny, int depth>
struct Census {
    static_assert(nx >= 8 && ny >= 8 && ny <= 4096);
    std::array<int, nx> rows;
    std::array<int, ny> columns;
    unsigned char live[nx * ny];
    int hits = 0, first = 0, moduli = 0, squares = 0;
    int over_x = ny > 2048 ? nx : 0, over_y = nx > 2048 ? ny : 0;
    int zero_x = 0, zero_y = 0;

    Census() {
        rows.fill(ny);
        columns.fill(nx);
        std::fill_n(live, nx * ny, 1);
    }

    static U x(int i) { return origin + 30 * i; }
    static U y(int j) { return origin + 6 + 30 * j; }

    // A corner match must agree per prime, even for an already struck cell.
    static int corner(int i, int n) {
        return i < 4 ? i : i >= n - 4 ? i - n + 8 : -1;
    }

    static U direct_corners(U q) {
        U mask = 0;
        U scale = power(2, 80, q) * 5 % q;
        for (int a = 0; a < 8; ++a) {
            int i = a < 4 ? a : nx - 8 + a;
            for (int b = 0; b < 8; ++b) {
                int j = b < 4 ? b : ny - 8 + b;
                U residue = __uint128_t(scale) * x(i) * y(j) % q;
                if (power(residue, U(1) << depth, q) == q - 1)
                    mask |= U(1) << (8 * a + b);
            }
        }
        return mask;
    }

    void join(U q) {
        ++moduli;
        bool check_x = over_x > 0, check_y = over_y > 0;
        Field field{double(q), 1.0 / double(q)};
        Lift shift = split(__uint128_t(1) << 80, q);
        double values[nx + ny], prefix[ny + 1];
        U scale = U(shift.low) * 5 % q;
        U stride = 30 * scale % q;
        U left = __uint128_t(scale) * x(0) % q;
        for (int i = 0; i < nx; ++i) {
            values[i] = left;
            zero_x += left == 0;
            left += stride;
            if (left >= q)
                left -= q;
        }
        for (int j = 0; j < ny; ++j)
            values[nx + j] = y(j) % q;
        for (int squaring = 0; squaring < depth; ++squaring)
            for (double &v : values)
                v = field.product(v, v);

        prefix[0] = 1;
        for (int j = 0; j < ny; ++j) {
            double v = values[nx + j];
            prefix[j + 1] = v == 0 ? prefix[j] : field.product(prefix[j], v);
        }
        double inverse = power(field.positive(prefix[ny]), q - 2, q);
        U right[ny], sorted[ny];
        int start[bins + 1]{};
        for (int j = ny - 1; j >= 0; --j) {
            if (!values[nx + j]) {
                ++zero_y;
                right[j] = q; // Sentinel outside the left residue range.
            } else {
                right[j] = field.positive(-field.product(inverse, prefix[j]));
                inverse = field.product(inverse, values[nx + j]);
            }
            ++start[right[j] % bins];
        }
        assert(field.positive(inverse) == 1);

        for (int h = 1; h <= bins; ++h)
            start[h] += start[h - 1];
        for (int j = ny - 1; j >= 0; --j)
            sorted[--start[right[j] % bins]] = (right[j] << 12) | j;

        U corners = 0;
        for (int i = 0; i < nx; ++i) {
            U key = field.positive(values[i]);
            int h = key % bins;
            for (int pos = start[h]; pos < start[h + 1]; ++pos) {
                if ((sorted[pos] >> 12) != key)
                    continue;
                ++hits;
                int j = sorted[pos] & 4095;
                int a = corner(i, nx), b = corner(j, ny);
                if (a >= 0 && b >= 0)
                    corners |= U(1) << (8 * a + b);
                Lift value = lift(__uint128_t(5) * x(i) * y(j), q, field, shift, depth);
                assert(value.low == -1);
                squares += I(value.high) % I(q) == 0;
                auto &cell = live[i * ny + j];
                if (cell) {
                    cell = 0;
                    ++first;
                    over_x -= --rows[i] == 2048;
                    over_y -= --columns[j] == 2048;
                }
            }
        }
        assert(corners == direct_corners(q));
        if (check_x && !over_x)
            std::fprintf(stderr, "All x rows fit at q=%llu ordinal=%d live=%d\n",
                         static_cast<unsigned long long>(q), moduli, nx * ny - first);
        if (check_y && !over_y)
            std::fprintf(stderr, "All y columns fit at q=%llu ordinal=%d live=%d\n",
                         static_cast<unsigned long long>(q), moduli, nx * ny - first);
    }

    template<typename Axis>
    void report_axis(const Axis &axis, int expected_over) const {
        int over = 0, excess = 0;
        for (int n : axis) {
            over += n > 2048;
            excess += std::max(0, n - 2048);
        }
        auto range = std::minmax_element(axis.begin(), axis.end());
        assert(over == expected_over);
        assert(std::accumulate(axis.begin(), axis.end(), 0) == nx * ny - first);
        std::printf(" %d %d %d %d", *range.first, *range.second, over, excess);
    }

    void report(int bits) const {
        std::printf("%d %d %d %d %d", bits, moduli, hits, first, nx * ny - first);
        report_axis(rows, over_x);
        report_axis(columns, over_y);
        std::putchar('\n');
        if (std::fwrite(live, 1, sizeof live, stdout) != sizeof live)
            std::abort();
    }
};

int main() {
    assert(std::fegetround() == FE_TONEAREST);
    test_lift();
    Census<17, 17, 3> toy;
    toy.join(17);
    assert(toy.zero_x == 1 && toy.zero_y == 1 && toy.hits == 128 && toy.first == 128);
    static Census<2053, 2970, 21> board;
    Certificates certificates;
    U q = step + 1;
    for (int bits : {32, 36, 38, 39, 40}) {
        for (; q < (U(1) << bits); q += step)
            if (certificates.prime(q))
                board.join(q);
        board.report(bits);
    }
    std::fprintf(stderr, "%d lifts, %d square strikes, %d x and %d y nonunits\n",
                 board.hits, board.squares, board.zero_x, board.zero_y);
    assert(board.moduli == 19588);
}
