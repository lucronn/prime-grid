// Build one common CRT progression for the negative quadratic Proth family.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <ctime>
#include <iostream>
#include <map>
#include <string>
#include <vector>

#include <gmpxx.h>

using Integer = mpz_class;
using Primes = std::vector<unsigned>;

struct Congruence {
    Integer residue;
    Integer modulus;
};

double cpu() {
    return double(std::clock()) / CLOCKS_PER_SEC;
}

Integer product(const Primes &values, size_t begin, size_t end) {
    if (end - begin <= 24) {
        Integer value = 1;
        for (size_t i = begin; i < end; ++i)
            value *= values[i];
        return value;
    }
    const size_t mid = begin + (end - begin) / 2;
    return product(values, begin, mid) * product(values, mid, end);
}

unsigned power_mod(unsigned value, unsigned exponent, unsigned p) {
    uint64_t base = value % p;
    uint64_t answer = 1;
    while (exponent) {
        if (exponent & 1)
            answer = answer * base % p;
        base = base * base % p;
        exponent >>= 1;
    }
    return static_cast<unsigned>(answer);
}

int nonresidue(unsigned p, unsigned rho) {
    if (p == 5)
        return 3 * power_mod(2, rho, p) % p;
    if (p % 4 == 3)
        return -1;
    if (p % 8 == 5)
        return 2;
    for (unsigned a = 3; a < p; a += 2)
        if (power_mod(a, (p - 1) / 2, p) == p - 1)
            return static_cast<int>(a);
    std::abort();
}

Integer inverse(const Integer &x, const Integer &m) {
    Integer result;
    if (!mpz_invert(result.get_mpz_t(), x.get_mpz_t(), m.get_mpz_t()))
        std::abort();
    return result;
}

Congruence merge(const std::vector<Congruence> &rows, size_t begin, size_t end) {
    if (end - begin == 1)
        return rows[begin];
    const size_t mid = begin + (end - begin) / 2;
    auto left = merge(rows, begin, mid);
    auto right = merge(rows, mid, end);
    if (left.modulus < right.modulus)
        std::swap(left, right);
    Integer reduced = left.modulus % right.modulus;
    Integer diff = (right.residue - left.residue) % right.modulus;
    Integer shift = (diff * inverse(reduced, right.modulus)) % right.modulus;
    if (shift < 0)
        shift += right.modulus;
    left.residue += left.modulus * shift;
    left.modulus *= right.modulus;
    return left;
}

int main(int argc, char **argv) {
    const unsigned bits = argc > 1 ? std::stoul(argv[1]) : 20;
    if (bits < 16 || bits > 25)
        return 2;
    const unsigned cutoff = 1u << bits;
    const unsigned m = (166096422u >> (25 - bits)) & ~1u;
    const unsigned e = m - 52;
    const unsigned rho = m + e;
    const unsigned long count = 13332059;
    const double begin = cpu();
    std::map<int, Primes> by_value;
    std::vector<bool> composite(cutoff / 2);
    size_t prime_count = 0;
    for (unsigned p = 3; p < cutoff; p += 2) {
        if (composite[p / 2])
            continue;
        if (p <= cutoff / p)
            for (unsigned j = p * p; j < cutoff; j += 2 * p)
                composite[j / 2] = true;
        const int a = nonresidue(p, rho);
        Integer symbol = a;
        Integer modulus = p;
        assert(mpz_jacobi(symbol.get_mpz_t(), modulus.get_mpz_t()) == -1);
        by_value[a].push_back(p);
        ++prime_count;
    }
    if (bits == 25)
        assert(prime_count == 2063688);
    std::vector<Congruence> rows;
    for (const auto &[a, primes] : by_value)
        rows.push_back({a, product(primes, 0, primes.size())});
    by_value.clear();
    std::sort(rows.begin(), rows.end(), [](const auto &x, const auto &y) {
        return x.modulus < y.modulus;
    });
    const double prepared = cpu();
    std::cout << "Wheel bits, primes, groups, preparation CPU " << bits << " "
              << prime_count << " " << rows.size() << " " << prepared - begin << std::endl;
    auto wheel = merge(rows, 0, rows.size());
    const double merged = cpu();
    const Integer reduced = (Integer(1) << m) % wheel.modulus;
    Integer k = ((wheel.residue - 1) * inverse(reduced, wheel.modulus)) % wheel.modulus;
    if (k < 0)
        k += wheel.modulus;
    if (mpz_even_p(k.get_mpz_t()))
        k += wheel.modulus;
    const Integer step = 2 * wheel.modulus;
    const unsigned long center = 4 * count * count;
    Integer chosen = Integer(center) << e;
    const Integer offset = (k - chosen % step + step) % step;
    assert(mpz_sizeinbase(offset.get_mpz_t(), 2) < e);
    chosen += offset;
    const double built = cpu();
    const Integer leading = chosen >> e;
    assert(leading == center && mpz_odd_p(chosen.get_mpz_t()));
    assert(leading >= (2 * count - 1) * (2 * count - 1));
    assert(leading < (2 * count + 1) * (2 * count + 1));
    assert(mpz_sizeinbase(chosen.get_mpz_t(), 2) <= m);
    const Integer residue = (1 + reduced * (chosen % wheel.modulus)) % wheel.modulus;
    assert(residue == wheel.residue);
    for (const auto &row : rows) {
        Integer delta = residue - row.residue;
        assert(mpz_divisible_p(delta.get_mpz_t(), row.modulus.get_mpz_t()));
    }
    const size_t wheel_bits = mpz_sizeinbase(wheel.modulus.get_mpz_t(), 2);
    std::cout << "Primorial bits, start bits lower, k mod 1000000007/1000000009 "
              << wheel_bits << " " << e + 23 - wheel_bits << " "
              << chosen % 1000000007 << " " << chosen % 1000000009 << "\n";
    std::cout << "Merge, lift, verify, total CPU " << merged - prepared << " "
              << built - merged << " " << cpu() - built << " " << cpu() - begin << "\n";
}
