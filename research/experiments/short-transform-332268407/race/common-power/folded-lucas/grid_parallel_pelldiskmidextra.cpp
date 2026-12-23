// Sieve only exact first powers, and emit each nonempty square progression.
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <ctime>
#include <numeric>
#include <utility>
#include <vector>

using I = std::int64_t;
using Wide = __int128;
constexpr I q = 166096406;
constexpr I width = 1 << 27;
constexpr I limit = 71582789;

static I mod(I x, I p) {
    I value = x % p;
    return value < 0 ? value + p : value;
}

static I two_power(I modulus) {
    I x = 1;
    for (int bit = 26; bit >= 0; --bit) {
        Wide square = Wide(x) * x;
        if (((q / 2) >> bit) & 1) square *= 2;
        x = square % modulus;
    }
    return x;
}

static I inverse(I x, I p) {
    I y = p, a = 1, b = 0;
    while (y) {
        I k = x / y;
        I remainder = x - y * k, coefficient = a - b * k;
        x = y;
        y = remainder;
        a = b;
        b = coefficient;
    }
    assert(x == 1);
    return mod(a, p);
}

static I sqrt_minus_one(I p) {
    for (I base = 2; base < p; ++base) {
        I x = base, value = 1;
        for (I n = (p - 1) / 4; n; n >>= 1) {
            if (n & 1) value = value * x % p;
            x = x * x % p;
        }
        if (value * value % p == p - 1) return value;
    }
    assert(false);
    return 0;
}

struct Witness {
    I prime;
    std::vector<unsigned char> square, norm;

    explicit Witness(I p) : prime(p), square(p), norm(p) {
        for (I x = 1; x < p; ++x) square[x * x % p] = 1;
        const I t = two_power(p);
        for (I j = 0; j < p; ++j) {
            const I ell = 1 + 10 * j;
            // Use 25*N, which has the same quadratic character as N.
            const I x = 3 - 4 * ell * t + t * t;
            const I z = 4 + 3 * ell * t - 2 * t * t;
            const I n = (x * x + z * z) % p;
            assert(n != 0);
            norm[j] = square[n];
        }
    }
};

struct Quadratic {
    I p, modulus, t, a, b, c;

    explicit Quadratic(I prime) : p(prime), modulus(p * p) {
        // Work modulo 5 p^2 before dividing the constant coefficient by five.
        const I m = 5 * modulus;
        t = two_power(m);
        const I square = Wide(t) * t % m;
        a = 100 * (square % modulus) % modulus;
        b = Wide(square) * mod(20 - 8 * t, modulus) % modulus;
        const I numerator = (5 + Wide(square) * mod(square - 4 * t + 3, m)) % m;
        assert(numerator % 5 == 0);
        c = numerator / 5;
    }

    I value(I j) const {
        I linear = (Wide(a) * j + b) % modulus;
        return (Wide(linear) * j + c) % modulus;
    }

    I lift(I root) const {
        I value_at_root = value(root);
        assert(value_at_root % p == 0);
        I slope = (2 * (a % p) * root + b) % p;
        I correction = mod(-(value_at_root / p) * inverse(slope, p), p);
        I lifted = root + p * correction;
        assert(value(lifted) == 0);
        return lifted;
    }
};

int main() {
    const auto begin = std::clock();
    std::vector<bool> composite(limit / 2 + 1);
    for (I p = 3; p * p <= limit; p += 2)
        if (!composite[p / 2])
            for (I n = p * p; n <= limit; n += 2 * p)
                composite[n / 2] = true;
    std::vector<Witness> witnesses;
    for (I r = 3; r < 512; r += 4)
        if (!composite[r / 2]) witnesses.emplace_back(r);

    std::vector<unsigned char> keep(width / 8, 255);
    std::vector<std::pair<I, I>> squares;
    I roots = 0, tested = 0, largest = 0, first_powers = 0, square_hits = 0;
    auto apply = [&](const Quadratic& poly, I root) {
        ++roots;
        const I p = poly.p;
        I next = poly.lift(root);
        if (next < width) squares.emplace_back(p, next);
        for (I j = root; j < width; j += p) {
            if (p % 8 == 1) {
                ++tested;
                bool found = false;
                for (const auto& row : witnesses) {
                    if (row.square[p % row.prime] == row.norm[j % row.prime]) continue;
                    if (row.prime > largest) largest = row.prime;
                    found = true;
                    break;
                }
                assert(found);
            }
            if (j == next) {
                ++square_hits;
                next += poly.modulus;
            } else {
                ++first_powers;
                keep[j / 8] &= ~(1u << (j % 8));
            }
        }
    };

    // At five the polynomial is linear with a simple root.
    apply(Quadratic(5), 4);
    I primes = 1;
    for (I p = 3; p <= limit; p += 2) {
        if (composite[p / 2]) continue;
        ++primes;
        if (p == 5) continue;
        if (p % 4 == 3) {
            const I t = two_power(p);
            assert(mod(t * t - 5, p) != 0);
            continue;
        }
        const Quadratic poly(p);
        const I t = poly.t % p;
        const I delta = (4 * t % p) * mod(t * t - 5, p) % p * sqrt_minus_one(p) % p;
        assert(delta != 0);
        const I denom = inverse(2 * poly.a % p, p);
        apply(poly, mod(-poly.b + delta, p) * denom % p);
        apply(poly, mod(-poly.b - delta, p) * denom % p);
    }
    assert(primes == 4205683 && roots == 4204959);
    assert(first_powers == 275690989 && square_hits == 9076822);
    assert(tested == 117407864 && largest == 239);
    // A common prime of the Gaussian coordinates away from 2 and 5 would
    // divide both 5 ell^2 - 4 and 5 ell - 2 t. Check even the unfiltered cubes.
    I checked = 0;
    for (const auto& [p, root] : squares) {
        for (I j = root; j < width; j += p * p) {
            if (!(keep[j / 8] & (1u << (j % 8)))) continue;
            const I ell = 1 + 10 * j;
            const I modulus = 5 * ell * ell - 4;
            const I t = two_power(modulus);
            const I twice_t = mod(t - (modulus - t), modulus);
            assert(std::gcd(5 * ell - twice_t, modulus) == 1);
            ++checked;
        }
    }
    std::fprintf(stderr, "Additional Gaussian gcd checks %lld\n", (long long)checked);
    std::fprintf(stderr, "First-power and square incidences %lld %lld\n",
                 (long long)first_powers, (long long)square_hits);
    std::fprintf(stderr, "p = 1 mod 8 checks and largest witness %lld %lld\n",
                 (long long)tested, (long long)largest);
    std::fprintf(stderr, "Native CPU seconds %.3f\n", double(std::clock() - begin) / CLOCKS_PER_SEC);
    if (std::fwrite(keep.data(), 1, keep.size(), stdout) != keep.size()) return 1;
    for (const auto& [p, j] : squares)
        std::printf("%lld %lld\n", (long long)p, (long long)j);
}
