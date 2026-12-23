// Independent trial mask via N=x^2+y^2 for the centered quadratic family.
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <ctime>
#include <numeric>
#include <vector>

using Int = std::int64_t;
constexpr Int q = 166096408;
constexpr Int size = 1 << 27;
constexpr Int limit = 71582789;

static Int mod(Int a, Int p) {
    Int r = a % p;
    return r < 0 ? r + p : r;
}

static Int power(Int a, Int e, Int p) {
    Int v = 1;
    while (e) {
        if (e & 1) v = v * a % p;
        a = a * a % p;
        e >>= 1;
    }
    return v;
}

static Int inverse(Int a, Int p) {
    Int x = mod(a, p), y = p, u = 1, v = 0;
    while (y) {
        Int quotient = x / y;
        Int r = x - quotient * y, coefficient = u - quotient * v;
        x = y;
        y = r;
        u = v;
        v = coefficient;
    }
    assert(x == 1);
    return mod(u, p);
}

static Int imaginary_unit(Int p) {
    for (Int a = 2; a < p; ++a) {
        const Int i = power(a, (p - 1) / 4, p);
        if (i != 1 && i != p - 1) {
            assert(i * i % p == p - 1);
            return i;
        }
    }
    assert(false);
    return 0;
}

// d has up to 33 bits. Its squared residues need more than 64 bits.
static Int common_divisor(Int j) {
    const Int d = 27 + 50 * j;
    Int residue = 1;
    static_assert((1 << 27) <= q && q < (1 << 28));
    for (int bit = 27; bit >= 0; --bit) {
        unsigned __int128 square = (unsigned __int128)residue * residue;
        if ((q >> bit) & 1) square *= 2;
        residue = square % d;
    }
    return std::gcd(residue - 5, d);
}

int main() {
    const auto begin = std::clock();
    std::vector<unsigned char> flags(size / 8, 255);
    auto strike = [&](Int j, Int p) {
        for (; j < size; j += p)
            flags[j / 8] &= ~(1u << (j % 8));
    };

    // 25(x+iy) = (3+4i)(Q-5+i t d). Divide before taking residues at 5.
    const Int t125 = power(2, q / 2, 125);
    assert(t125 == 16);
    for (Int j = 0; j < 5; ++j) {
        const Int h = t125 * t125 - 5, z = t125 * (27 + 50 * j);
        const Int a = 3 * h - 4 * z, b = 4 * h + 3 * z;
        assert(a % 25 == 0 && b % 25 == 0);
        const Int x = a / 25, y = b / 25;
        assert(25 * (x * x + y * y) == h * h + z * z);
        const bool hit = (x * x + y * y) % 5 == 0;
        assert(hit == (j == 0));
        if (hit) strike(j, 5);
    }

    std::vector<bool> composite(limit / 2 + 1);
    Int primes = 1, split = 0, merged = 0, inert = 0;
    for (Int p = 3; p <= limit; p += 2) {
        if (composite[p / 2]) continue;
        ++primes;
        if (p * p <= limit)
            for (Int n = p * p; n <= limit; n += 2 * p)
                composite[n / 2] = true;
        if (p == 5) continue;
        const Int t = power(2, q / 2, p);
        const Int h = mod(t * t - 5, p);
        // An inert hit requires both coordinates to vanish, so h = 0.
        if (p % 4 == 3 && h != 0) continue;
        const Int x0 = mod(3 * h - 108 * t, p);
        const Int y0 = mod(4 * h + 81 * t, p);
        const Int dx = mod(-200 * t, p), dy = 150 * t % p;
        auto mark = [&](Int j) {
            const Int x = (x0 + dx * j) % p, y = (y0 + dy * j) % p;
            const Int z = t * ((27 + 50 * j) % p) % p;
            assert((x * x + y * y) % p == 0);
            assert((h * h + z * z) % p == 0);
            assert((x == 0 && y == 0) == (h == 0));
            strike(j, p);
        };
        if (p % 4 == 3) {
            const Int root = x0 * inverse(-dx, p) % p;
            assert(p == 251 && root == 135);
            mark(root);
            ++inert;
            std::fprintf(stderr, "Inert p=%lld j=%lld\n", (long long)p, (long long)root);
            continue;
        }
        ++split;
        const Int i = imaginary_unit(p);
        auto solve = [&](Int root) {
            const Int slope = mod(dx - root * dy, p);
            return mod(root * y0 - x0, p) * inverse(slope, p) % p;
        };
        const Int first = solve(i), other = solve(p - i);
        assert((first == other) == (h == 0));
        mark(first);
        if (first != other) {
            mark(other);
        } else {
            ++merged;
            std::fprintf(stderr, "Merged p=%lld j=%lld\n", (long long)p, (long long)first);
        }
    }
    assert(primes == 4205683 && split == 2102479 && merged == 0 && inert == 1);
    std::fprintf(stderr, "Primes, split excluding 5, merged, inert, CPU seconds %lld %lld %lld %lld %.3f\n",
        (long long)primes, (long long)split, (long long)merged, (long long)inert,
        double(std::clock() - begin) / CLOCKS_PER_SEC);

    const auto start = std::clock();
    Int tested = 0, common = 0;
    for (Int index = 0; index < size / 8; ++index) {
        unsigned bits = flags[index];
        while (bits) {
            Int j = 8 * index + __builtin_ctz(bits);
            ++tested;
            Int g = common_divisor(j);
            if (g > 1) {
                ++common;
                std::fprintf(stderr, "Nonprimitive j=%lld gcd=%lld\n", (long long)j, (long long)g);
            }
            bits &= bits - 1;
        }
    }
    std::fprintf(stderr, "Tested, nonprimitive, CPU seconds %lld %lld %.3f\n",
        (long long)tested, (long long)common, double(std::clock() - start) / CLOCKS_PER_SEC);
    assert(tested == 15190681 && common == 0);
    return std::fwrite(flags.data(), 1, flags.size(), stdout) == flags.size() ? 0 : 1;
}
