// Count stage-two traces for B1 < prime q <= B2. A trace at kD with
// displacement b covers both kD-b and kD+b. Setup and GCD costs are excluded.
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>

constexpr int lower = 2'000'000;
constexpr std::array endpoints = {
    5'000'000, 10'000'000, 20'000'000, 30'000'000, 40'000'000, 50'000'000,
    60'000'000, 80'000'000, 100'000'000, 150'000'000, 200'000'000
};

// Independent prime counts via a combinatorial sieve on floor(n/i) and
// all smaller integers through sqrt(n). Neither table uses the bitmap.
int prime_count(int n) {
    const int root = static_cast<int>(std::sqrt(n));
    std::vector<int> small(root+1), large(root+1);
    for (int i = 1; i <= root; ++i) {
        small[i] = i - 1;
        large[i] = n / i - 1;
    }
    for (int p = 2; p <= root; ++p) {
        const int prior = small[p-1];
        if (small[p] == prior) continue;
        const int stop = std::min(root, n / (p*p));
        for (int i = 1; i <= stop; ++i) {
            const int j = i*p;
            large[i] -= (j <= root ? large[j] : small[n/j]) - prior;
        }
        for (int i = root; i >= p*p; --i) small[i] -= small[i/p] - prior;
    }
    return large[1];
}

struct OddSieve {
    static constexpr int limit = endpoints.back();
    std::vector<uint64_t> composite;

    bool prime(int odd) const {
        return !(composite[odd / 128] & (uint64_t{1} << ((odd / 2) % 64)));
    }

    OddSieve() : composite(limit / 128 + 1) {
        composite[0] = 1;
        for (int p = 3; p*p <= limit; p += 2) {
            if (!prime(p)) continue;
            for (int i = p*p; i <= limit; i += 2*p)
                composite[i / 128] |= uint64_t{1} << ((i / 2) % 64);
        }
    }
};

// Optional D=30 with offsets 1,7,11,13 and their complements 30-b.
// Each fixed b and parity of k gives a path through ... kD-b, kD+b,
// (k+2)D-b, (k+2)D+b ... . Missing primes break the path. Greedily
// pairing the first two consecutive vertices maximizes each run's matching.
struct Wider30 {
    int waiting[2][15]{};
    int pairs = 0, longer = 0;

    void add(int q, int k, int delta) {
        const int b = std::abs(delta);
        int& previous = waiting[k % 2][b];
        const int distance = delta > 0 ? b : 30 - b;
        if (previous == q - 2*distance) {
            ++pairs;
            if (distance > 15) ++longer;
            previous = 0;
        } else {
            previous = q;
        }
    }
};

template<int D> struct Nearest {
    static_assert(D <= 256 && D % 2 == 0);
    int first = 0, last = 0, active = 0, pairs = 0, singles = 0;
    int mirrored = 0, babies = 0;
    uint64_t left = 0, right = 0, valid = 0;
    Wider30 wider;

    Nearest() {
        for (int b = 1; b < D/2; b += 2) {
            if (std::gcd(b, D) != 1) continue;
            valid |= uint64_t{1} << (b/2);
            ++babies;
        }
    }

    void finish_center() {
        pairs += std::popcount(left & right);
        singles += std::popcount(left ^ right);
        left = right = 0;
    }

    void add(int q, const OddSieve& sieve) {
        const int k = (q + D/2) / D;
        const int delta = q - k*D;
        const int b = std::abs(delta);
        const uint64_t mask = uint64_t{1} << (b/2);
        if (b == 0 || b >= D/2 || !(mask & valid))
            throw std::runtime_error("degenerate or inadmissible displacement");
        if (k != last) {
            finish_center();
            if (!first) first = k;
            last = k;
            ++active;
        }
        auto& side = delta < 0 ? left : right;
        if (side & mask) throw std::runtime_error("duplicate prime");
        side |= mask;
        // Independent check from the upper member. Restrict the mirror
        // strictly to the interval even for an incomplete first center.
        if (delta > 0 && q - 2*b > lower && sieve.prime(q - 2*b)) ++mirrored;
        if constexpr (D == 30) wider.add(q, k, delta);
    }

    void report(int upper, int count) const {
        // Include the partial final center without closing it for later B2.
        const int np = pairs + std::popcount(left & right);
        const int ns = singles + std::popcount(left ^ right);
        const int steps = last - first;
        if (np != mirrored || ns + 2*np != count || active > steps + 1)
            throw std::runtime_error("interval accounting mismatch");
        std::cout << upper << ' ' << D << ' ' << babies << ' ' << count
                  << ' ' << ns << ' ' << np << ' ' << ns + np
                  << ' ' << first << ' ' << last << ' ' << active
                  << ' ' << steps << ' ' << steps + ns + np;
        if constexpr (D == 30) {
            if (wider.pairs < np || 2*wider.pairs > count)
                throw std::runtime_error("extended displacement mismatch");
            std::cout << ' ' << wider.pairs << ' ' << wider.longer
                      << ' ' << count - wider.pairs << ' ' << wider.pairs - np;
        }
        std::cout << '\n';
    }
};

int main() try {
    const OddSieve sieve;
    Nearest<30> d30;
    Nearest<60> d60;
    Nearest<90> d90;
    Nearest<210> d210;
    const int initial = prime_count(lower);
    int count = 0, q = lower + 1;
    std::cout << "# B1=" << lower << " pi(B1)=" << initial
              << " giant_steps=k_last-k_first after computing initial giant(s)\n"
              << "# B2 D babies primes singles pairs traces k_first k_last nonempty_centers"
                 " giant_steps traces_plus_steps [D30_8baby_pairs long_pairs traces saved]\n";
    for (const int upper : endpoints) {
        for (; q <= upper; q += 2) {
            if (!sieve.prime(q)) continue;
            ++count;
            d30.add(q, sieve);
            d60.add(q, sieve);
            d90.add(q, sieve);
            d210.add(q, sieve);
        }
        if (prime_count(upper) != initial + count)
            throw std::runtime_error("prime count mismatch");
        d30.report(upper, count);
        d60.report(upper, count);
        d90.report(upper, count);
        d210.report(upper, count);
    }
    std::cout << "# PASS all interval counts and mirrored pairs\n";
} catch (const std::exception& ex) {
    std::cerr << ex.what() << '\n';
    return 1;
}
