// Check the divisor boxes from their largest prime 1 + c*w downwards.
// Build with clang++ -O3 -std=c++17. No inputs or external tables.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <vector>

namespace {
constexpr unsigned limit = 536'838'144 / 2;
constexpr unsigned threshold = 10;
constexpr unsigned block = 16'384;

// Bit t denotes the odd integer 2*t+1. All queries use this indexing.
class OddSieve {
    std::vector<std::uint64_t> composite;

    void strike(unsigned t) {
        composite[t / 64] |= std::uint64_t{1} << (t % 64);
    }

public:
    OddSieve() : composite(limit / 64 + 1) {
        strike(0);
        for (unsigned p = 3; p * p <= 2 * limit + 1; p += 2) {
            if (!prime(p / 2)) continue;
            for (unsigned t = p * p / 2; t <= limit; t += p) strike(t);
        }
    }

    bool prime(unsigned t) const {
        return ((composite[t / 64] >> (t % 64)) & 1) == 0;
    }
};

struct Endpoint {
    unsigned rest;
    unsigned kernel;
    unsigned tau;

    // If p^e divides w, the labels for d=w/p^j must all be prime, 1<=j<=e.
    void remove_power(unsigned t, unsigned p, const OddSieve& sieve) {
        unsigned kept = 0;
        bool allowed = true;
        do {
            rest /= p;
            t /= p;
            allowed = allowed && sieve.prime(t);
            if (allowed) {
                kernel *= p;
                ++kept;
            }
        } while (rest % p == 0);
        tau *= kept + 1;
    }
};

unsigned check_divisors(unsigned t, const Endpoint& row, const OddSieve& sieve) {
    std::vector<unsigned> divisors;
    divisors.reserve(row.tau);
    for (unsigned d = 1; d * d <= row.kernel; ++d) {
        if (row.kernel % d != 0) continue;
        divisors.push_back(d);
        if (d * d != row.kernel) divisors.push_back(row.kernel / d);
    }
    unsigned hits = 0;
    for (unsigned w : divisors) {
        const unsigned half_c = t / w;
        unsigned count = 0;
        for (unsigned d : divisors) {
            if (w % d != 0) continue;
            if (!sieve.prime(half_c * d)) {
                count = 0;
                break;
            }
            ++count;
        }
        if (count >= threshold) {
            std::cout << "tau " << count << " c " << 2 * half_c << " w " << w
                      << " top " << 2 * t + 1 << '\n';
            ++hits;
        }
    }
    return hits;
}
}  // namespace

int main() {
    // Odd c forces c=1 by d=1. Then w is a power of two, and d=8 fails.
    // For even c, t=c*w/2 is an integer and w divides t.
    const OddSieve sieve;
    std::vector<unsigned> primes{2};
    for (unsigned p = 3; p * p <= limit; p += 2) {
        if (sieve.prime(p / 2)) primes.push_back(p);
    }

    std::vector<Endpoint> rows(block);
    unsigned endpoints = 0;
    unsigned kernels = 0;
    unsigned hits = 0;
    for (unsigned lo = 1; lo <= limit; lo += block) {
        const unsigned hi = std::min(limit + 1, lo + block);
        for (unsigned t = lo; t < hi; ++t) {
            rows[t - lo] = {sieve.prime(t) ? t : 0, 1, 1};
        }
        for (unsigned p : primes) {
            if (p * p >= hi) break;
            const unsigned first = std::max(p * p, (lo + p - 1) / p * p);
            for (unsigned t = first; t < hi; t += p) {
                auto& row = rows[t - lo];
                if (row.rest) row.remove_power(t, p, sieve);
            }
        }
        for (unsigned t = lo; t < hi; ++t) {
            auto& row = rows[t - lo];
            if (!row.rest) continue;
            ++endpoints;
            // Every prime through sqrt(t) has been removed above.
            if (row.rest > 1) row.remove_power(t, row.rest, sieve);
            if (row.tau < threshold) continue;
            ++kernels;
            hits += check_divisors(t, row, sieve);
        }
    }
    std::cout << "odd prime endpoints " << endpoints << " kernels with tau >= "
              << threshold << ' ' << kernels << " hits " << hits << '\n';
}
