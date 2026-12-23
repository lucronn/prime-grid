// Enumerate the three-prime starts whose class triangles fit all 35 targets.
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <vector>

#ifdef NDEBUG
#error Enable assertions
#endif

using Integer = std::int64_t;
constexpr Integer first = 14933623, step = 30030;
constexpr Integer high = first + 12*step + 6;
constexpr Integer cap = high + first - 6 - 3;
constexpr Integer N = 1 << 14;

Integer inverse(Integer a, Integer mod) {
    Integer r = mod, s = 0, t = 1;
    a = (a % mod + mod) % mod;
    while (a) {
        const Integer q = r/a;
        const Integer next = r-q*a;
        r = a;
        a = next;
        const Integer coefficient = s-q*t;
        s = t;
        t = coefficient;
    }
    assert(r == 1);
    return (s%mod+mod)%mod;
}

struct Census {
    const std::vector<bool>& prime;
    std::vector<Integer> group[3];
    Integer d, low, top, hits = 0, pairs = 0;

    Census(const std::vector<bool>& sieve, Integer divisor) : prime(sieve), d(divisor) {
        low = (high-3)/(2*d)+1;
        top = (cap-3)/(2*d);
        assert(2*low > top);
        for (int row = 0; row < 13; ++row) {
            for (int j = -6; j <= 6; ++j) {
                Integer p = first+step*row+j;
                if (prime[p]) group[p%3].push_back((p-3)/2);
            }
        }
        assert(group[1].size() == 23 && group[2].size() == 12);
    }

    bool fits(Integer own, Integer other, int residue) const {
        // As the other coefficient increases by own, the own coefficient
        // decreases by other. The least nonnegative solution minimizes a+2b.
        const Integer scale = inverse(other, own)*(N/d) % own;
        for (Integer u : group[residue]) {
            const Integer b = (u*scale) % own;
            const Integer num = u*(N/d) - b*other;
            assert(num % own == 0);
            if (num < 0 || num/own + 2*b > N) return false;
        }
        return true;
    }

    void check(Integer p, Integer q) {
        const Integer y = 3+2*d*q;
        if (y%3 != 2 || !prime[y] || std::gcd(p, q) != 1) return;
        ++pairs;
        if (!fits(p, q, 1) || !fits(q, p, 2)) return;
        ++hits;
        std::cout << d << ' ' << 3+2*d*p << ' ' << y << '\n';
    }

    void from_step(Integer p, Integer k) {
        // The first three cells in the center residue are six apart,
        // so k Q = 3 N/d mod P. Account for even P without inverting N.
        const Integer divisor = std::gcd(p, k);
        if ((3*N/d) % divisor) return;
        const Integer modulus = p/divisor;
        const Integer residue = inverse(k/divisor, modulus)*(3*N/d/divisor) % modulus;
        const Integer begin = low + (residue+modulus-low%modulus)%modulus;
        for (Integer q = begin; q <= top; q += modulus) check(p, q);
    }

    void scan() {
        for (Integer p = low; p <= top; ++p) {
            const Integer x = 3+2*d*p;
            if (x%3 != 1 || !prime[x]) continue;
            if (d >= 256) {
                for (Integer q = low; q <= top; ++q) check(p, q);
                continue;
            }
            // All b are in [0,N/2]. Equal differences in b must be equal
            // as integers because P>N. Thus |k| <= N/4 and |w| <= N/24.
            assert(p > N && p > 3*N/d);
            constexpr Integer delta = N/24;
            for (Integer mult = p; mult <= 5005*(N/4)+delta; mult += p) {
                const Integer k = (mult+2502)/5005;
                if (k > N/4 || std::abs(5005*k-mult) > delta) continue;
                from_step(p, k);
                from_step(p, -k);
            }
        }
        std::cerr << "d, pairs checked, triangle survivors " << d << ' ' << pairs << ' ' << hits << '\n';
    }
};

int main() {
    std::vector<bool> prime(cap+1, true);
    prime[0] = prime[1] = false;
    for (Integer i = 2; i*i <= cap; ++i) {
        if (prime[i]) {
            for (Integer j = i*i; j <= cap; j += i) prime[j] = false;
        }
    }
    for (Integer d = 1; d <= N; d *= 2) Census(prime, d).scan();
}
