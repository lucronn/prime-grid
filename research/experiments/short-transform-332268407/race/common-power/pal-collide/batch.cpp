#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>

using u64 = std::uint64_t;
using u128 = unsigned __int128;
using Triple = std::array<std::int64_t, 3>;

struct Modulus {
    u64 q;
    u64 inverse;

    explicit Modulus(u64 p) : q(p), inverse(UINT64_MAX / p) {}

    u64 reduce(u64 x) const {
        const u64 estimate = (u128(x) * inverse) >> 64;
        const u64 r = x - estimate * q;
        return r < q ? r : r - q;
    }

    u64 residue(std::int64_t x) const {
        return x < 0 ? q - reduce(-x) : reduce(x);
    }

    u64 power2(unsigned exponent) const {
        u64 a = 1;
        for (int i = 31 - __builtin_clz(exponent); i >= 0; --i) {
            a = reduce(a * a * (1 + ((exponent >> i) & 1)));
        }
        return a;
    }

    // Compute z^j for z^3 = -z^2 + 2z + 8.
    std::array<u64, 3> coefficients(unsigned j) const {
        u64 a = 1, b = 0, c = 0;
        const u64 square = q * q;
        for (int i = 31 - __builtin_clz(j); i >= 0; --i) {
            const u64 x = reduce(a*a + 16*b*c + 8*(square - c*c));
            const u64 y = reduce(2*a*b + 4*b*c + 6*c*c);
            const u64 z = reduce(b*b + 2*a*c + 2*(square - b*c) + 3*c*c);
            if ((j >> i) & 1) {
                a = reduce(8*z);
                b = reduce(x + 2*z);
                c = reduce(y + q - z);
            } else {
                a = x;
                b = y;
                c = z;
            }
        }
        return {a, b, c};
    }
};

int main() {
    unsigned exponent, suffix, lower, upper;
    if (!(std::cin >> exponent >> suffix >> lower >> upper)) return 1;
    assert(exponent && suffix && lower >= (1u << 16) && !(lower & 1));
    assert(lower < upper && upper <= (1u << 28));
    std::vector<Triple> rows;
    Triple row;
    while (std::cin >> row[0] >> row[1] >> row[2]) rows.push_back(row);
    assert(!rows.empty());

    std::vector<unsigned> primes;
    for (unsigned p = 3; p*p <= upper; p += 2) {
        bool prime = true;
        for (unsigned q : primes) {
            if (q*q > p) break;
            if (p % q == 0) {
                prime = false;
                break;
            }
        }
        if (prime) primes.push_back(p);
    }

    std::vector<unsigned> first(rows.size());
    constexpr unsigned span = 1u << 18;
    unsigned tested = 0;
    for (unsigned start = lower + 1; start <= upper; start += span) {
        unsigned stop = std::min(start + span, upper + 1);
        std::vector<unsigned char> composite(span / 2);
        for (unsigned p : primes) {
            unsigned multiple = ((start + p - 1) / p) * p;
            if (!(multiple & 1)) multiple += p;
            for (unsigned n = multiple; n < stop; n += 2*p) {
                composite[(n-start)/2] = 1;
            }
        }
        for (unsigned q = start; q < stop; q += 2) {
            if ((q % 16 != 1 && q % 16 != 7) || composite[(q-start)/2]) continue;
            ++tested;
            const Modulus ring(q);
            const auto [a, b, c] = ring.coefficients(suffix);
            const u64 target = ring.power2(exponent);
            for (std::size_t i = 0; i < rows.size(); ++i) {
                if (first[i]) continue;
                const auto &v = rows[i];
                const u64 x = ring.reduce(a * ring.residue(v[0]) +
                                          b * ring.residue(v[1]) +
                                          c * ring.residue(v[2]));
                if (ring.reduce(x*x) == target) first[i] = q;
            }
        }
    }

    std::cout << tested << '\n';
    for (auto factor : first) std::cout << factor << '\n';
}
