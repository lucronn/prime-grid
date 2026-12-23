/* Bound the bit savings from a common modulus in proth_binary_phase.md. */
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <vector>

using Integer = std::int64_t;
constexpr Integer N = 10'000'000;
constexpr Integer D = 5 * 13 * 17 * 29;
constexpr Integer T = D * N / 4;

struct Counts {
    Integer one;
    Integer three;

    // Classify odd multiples by residue modulo four.
    void remove(Integer p, Counts through_quotient, Counts below_p) {
        Counts remaining{through_quotient.one - below_p.one,
                         through_quotient.three - below_p.three};
        if (p % 4 == 3) {
            std::swap(remaining.one, remaining.three);
        }
        one -= remaining.one;
        three -= remaining.three;
    }
};

static Counts odd_from_three(Integer x) {
    return {(x - 1) / 4, (x + 1) / 4};
}

static Counts odd_primes(Integer limit) {
    const Integer root = static_cast<Integer>(std::sqrt(limit));
    assert(root * root <= limit && limit < (root + 1) * (root + 1));
    std::vector<Counts> small(root + 1), large(root + 1);
    for (Integer i = 1; i <= root; ++i) {
        small[i] = odd_from_three(i);
        large[i] = odd_from_three(limit / i);
    }

    for (Integer p = 3; p <= root; p += 2) {
        const Counts below_p = small[p - 1];
        if (small[p].one == below_p.one && small[p].three == below_p.three) {
            continue;
        }
        // Descending endpoints preserve the previous sieve stage at x/p.
        const Integer last = std::min(root, limit / (p * p));
        for (Integer i = 1; i <= last; ++i) {
            const Integer index = i * p;
            const Counts quotient = index <= root ? large[index] : small[limit / index];
            large[i].remove(p, quotient, below_p);
        }
        for (Integer x = root; x >= p * p; --x) {
            small[x].remove(p, small[x / p], below_p);
        }
    }
    return large[1];
}

static int bit_length(Integer x) {
    int width = 0;
    while (x > 0) {
        x /= 2;
        ++width;
    }
    return width;
}

int main() {
    const Counts excluded = odd_primes(N);
    assert(excluded.one == 332'180);
    assert(1 + excluded.one + excluded.three == 664'579);
    std::cout << "Upper endpoint, primes 1 mod 4 above N, bits, weight\n";
    const std::array<Integer, 4> divisors{1, 5 * 13, 17 * 29, 13 * 17 * 29};
    Integer loss_bound = 0;
    Integer weight = 1;
    for (Integer divisor : divisors) {
        const Integer upper = T / divisor;
        const Integer count = odd_primes(upper).one - excluded.one;
        const int bits = bit_length(upper);
        std::cout << upper << ' ' << count << ' ' << bits << ' ' << weight << '\n';
        loss_bound += weight * count * bits;
        weight *= 2;
    }
    std::cout << "Log2 savings below " << loss_bound << " bits\n";
    assert(loss_bound == 63'973'023'970);

    constexpr Integer m = 125'000'000, k = 41'096'440;
    constexpr Integer r_bits = 816'504;  // proth_binary_aligned.py
    constexpr Integer squares = 2 * (m - 2 + k + r_bits - 1);
    std::cout << "Binary squarings at least " << squares << '\n';
    std::cout << "Labels, strict lower log2, strict upper log2, minimum bytes,"
                 " savings bound (%), read+write (ZB), years at 1 TB/s\n";
    for (Integer labels : {6'000'000, 8'994'752}) {
        const Integer product_lower = labels * 332'192'839;
        const Integer lcm_lower = product_lower - loss_bound;
        const Integer lcm_upper = labels * 332'192'882;
        const Integer bytes = lcm_lower / 8 + 1;
        const long double traffic = 2.0L * bytes * squares;
        constexpr Integer seconds_per_year = 365 * 86'400 + 21'600;
        std::cout << labels << ' ' << lcm_lower << ' ' << lcm_upper << ' ' << bytes
                  << ' ' << std::setprecision(11) << 100.0L * loss_bound / product_lower
                  << ' ' << traffic / 1e21L << ' ' << traffic / 1e12L / seconds_per_year
                  << '\n';
    }
}
