// Trial mask from the two linear forms x and z, checked against the original N.
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <ctime>
#include <numeric>
#include <vector>

using Int = std::int64_t;
constexpr Int q = 166096406;
constexpr Int size = 1 << 27;
constexpr Int limit = 71582789;

static Int mod(Int x, Int p) {
    Int v = x % p;
    return v < 0 ? v + p : v;
}

static Int power(Int a, Int exponent, Int p) {
    Int result = 1;
    while (exponent) {
        if (exponent & 1) result = result * a % p;
        a = a * a % p;
        exponent >>= 1;
    }
    return result;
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

// For p = 1 mod 4 a nonresidue to this power has order four.
static Int imaginary_unit(Int p) {
    for (Int a = 2; a < p; ++a) {
        Int i = power(a, (p - 1) / 4, p);
        if (i != 1 && i != p - 1) {
            assert(i * i % p == p - 1);
            return i;
        }
    }
    assert(false);
    return 0;
}

// A common odd divisor of x and z away from 5 must divide both
// 5 ell^2 - 4 and 5 ell - 2t.  The first fits in a signed 64-bit word.
static bool primitive(Int j) {
    const Int ell = 1 + 10 * j;
    const Int modulus = 5 * ell * ell - 4;
    if (modulus == 1) return true;
    Int twice_t = 1;
    constexpr int exponent = q / 2 + 1;
    static_assert((1 << 26) <= exponent && exponent < (1 << 27));
    for (int bit = 26; bit >= 0; --bit) {
        unsigned __int128 square = (unsigned __int128)twice_t * twice_t;
        if ((exponent >> bit) & 1) square *= 2;
        twice_t = square % modulus;
    }
    return std::gcd(5 * ell - twice_t, modulus) == 1;
}

int main() {
    const auto begin = std::clock();
    std::vector<unsigned char> flags(size / 8, 255);
    auto strike = [&](Int j, Int p) {
        for (; j < size; j += p)
            flags[j / 8] &= ~(1u << (j % 8));
    };

    // N is odd. At five, divide the two numerators before reduction.
    const Int t25 = power(2, q / 2, 25);
    assert(t25 == 8);
    for (Int j = 0; j < 5; ++j) {
        Int ell = 1 + 10 * j;
        Int a = 3 - 4 * ell * t25 + t25 * t25;
        Int b = 4 + 3 * ell * t25 - 2 * t25 * t25;
        assert(a % 5 == 0 && b % 5 == 0);
        const Int x = a / 5, z = b / 5;
        const bool hit = (x * x + z * z) % 5 == 0;
        assert(hit == (j == 4));
        if (hit) strike(j, 5);
    }

    std::vector<bool> composite(limit / 2 + 1);
    Int primes = 1, split = 0, merged = 0, inert_hits = 0;
    for (Int p = 3; p <= limit; p += 2) {
        if (composite[p / 2]) continue;
        ++primes;
        if (p * p <= limit)
            for (Int n = p * p; n <= limit; n += 2 * p)
                composite[n / 2] = true;
        if (p == 5) continue;
        const Int t = power(2, q / 2, p);
        const Int square = t * t % p;
        const bool singular = mod(square - 5, p) == 0;
        // Inert primes require both coordinates zero, so 3x + 4z = 0.
        if (p % 4 == 3 && !singular) continue;
        // Work with 5x and 5z, each evaluated first at j=0.
        const Int a = mod(3 - 4 * t + square, p);
        const Int b = mod(4 + 3 * t - 2 * square, p);
        auto mark = [&](Int j) {
            const Int ell = (1 + 10 * j) % p;
            const Int elt = ell * t % p;
            const Int x = mod(3 - 4 * elt + square, p);
            const Int z = mod(4 + 3 * elt - 2 * square, p);
            assert((x * x + z * z) % p == 0);
            assert((x == 0 && z == 0) == singular);
            const Int k = mod(square - 4 * elt + 5 * (ell * ell % p) - 2, p);
            assert((5 + square * k) % p == 0);
            strike(j, p);
        };
        if (p % 4 == 3) {
            const Int root = a * inverse(40 * t, p) % p;
            mark(root);
            ++inert_hits;
            std::fprintf(stderr, "Inert hit p=%lld j=%lld\n", (long long)p, (long long)root);
            continue;
        }
        ++split;
        const Int i = imaginary_unit(p);
        auto solve = [&](Int unit) {
            const Int slope = mod(40 + 30 * unit, p) * t % p;
            return mod(a - unit * b, p) * inverse(slope, p) % p;
        };
        const Int first = solve(i), other = solve(p - i);
        assert((first == other) == singular);
        mark(first);
        if (first != other) mark(other);
        else ++merged;
    }
    assert(primes == 4205683);
    assert(split == 2102479 && merged == 0 && inert_hits == 0);
    std::fprintf(stderr, "Primes, split excluding 5, merged, inert hits, CPU seconds %lld %lld %lld %lld %.3f\n",
        (long long)primes, (long long)split, (long long)merged, (long long)inert_hits,
        double(std::clock() - begin) / CLOCKS_PER_SEC);
    const auto start = std::clock();
    Int tested = 0, common = 0;
    for (Int index = 0; index < size / 8; ++index) {
        unsigned bits = flags[index];
        while (bits) {
            Int j = 8 * index + __builtin_ctz(bits);
            ++tested;
            if (!primitive(j)) {
                ++common;
                std::fprintf(stderr, "Nonprimitive j=%lld\n", (long long)j);
            }
            bits &= bits - 1;
        }
    }
    std::fprintf(stderr, "Tested, nonprimitive, CPU seconds %lld %lld %.3f\n",
        (long long)tested, (long long)common, double(std::clock() - start) / CLOCKS_PER_SEC);
    assert(tested == 15252215 && common == 0);
    return std::fwrite(flags.data(), 1, flags.size(), stdout) == flags.size() ? 0 : 1;
}
