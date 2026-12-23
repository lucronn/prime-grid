// Trial factors for (x_i x_j x_k x_l)^(2^22)+1, i<j<k<l.
// Read sorted, scaled primes and trial primes from gfn_quartets.py.
#include "quartet_pairs.h"

#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace {
using namespace quartet_pairs;
constexpr Word length = 1UL << 22;

Powers fermat_powers(Axis values, Word q) {
    for (Word& x : values) {
        for (int bit = 0; bit < 22; ++bit) x = Wide(x)*x % q;
    }
    return Powers(values, q);
}

double seconds(Clock::time_point start) {
    return std::chrono::duration<double>(Clock::now()-start).count();
}

void compare(const Axis& axes, const std::vector<Word>& primes) {
    Search search;
    for (int pass = 0; pass < 2; ++pass) {
        double times[2] = {};
        size_t hits = 0;
        for (int sample = 0; sample < 32; ++sample) {
            Word q = primes[sample*(primes.size()-1)/31];
            std::vector<Index> found[2];
            for (int method : {pass, 1-pass}) {
                const auto start = Clock::now();
                const Powers powers = fermat_powers(axes, q);
                auto record = [&](Index pair, Index k, Index l) {
                    found[method].push_back(rank(pair, k, l));
                };
                if (method == 0) search.scan(powers, q, record);
                else search.join(powers, q, record);
                times[method] += seconds(start);
            }
            std::sort(found[1].begin(), found[1].end());
            require(found[0] == found[1], "missing or duplicate pair match");
            hits += found[0].size();
        }
        std::cerr << "sample " << times[0] << ' ' << times[1] << ' ' << hits << '\n';
    }
}

// Verify every retained certificate by a fresh GMP power of the actual base.
// This walk visits ranks in order and does not use the pair table.
size_t verify(const Axis& axes, const std::vector<Index>& factors) {
    size_t total = 0, rank = 0;
    mpz_class base, q, residue;
    for (int l = 3; l < count; ++l) {
        for (int k = 2; k < l; ++k) {
            for (int j = 1; j < k; ++j) {
                base = axes[l];
                base *= axes[k];
                base *= axes[j];
                for (int i = 0; i < j; ++i) {
                    const Index t = factors[rank++];
                    if (!t) continue;
                    q = 2*length*t+1;
                    const mpz_class b = base*axes[i];
                    mpz_powm_ui(residue.get_mpz_t(), b.get_mpz_t(), length, q.get_mpz_t());
                    require(residue == q-1, "invalid divisor");
                    ++total;
                }
            }
        }
    }
    require(rank == factors.size(), "incomplete verification");
    return total;
}
}

int main() try {
    Axis axes;
    for (Word& x : axes) require(bool(std::cin >> x) && x >= 912987 && x < (1UL<<21), "bad axis");
    std::vector<Word> primes;
    Word q;
    while (std::cin >> q) {
        require(q > 1 && q < (1UL<<44) && q % (2*length) == 1, "bad trial prime");
        require(primes.empty() || primes.back() < q, "unsorted primes");
        primes.push_back(q);
    }
    require(std::cin.eof() && primes.size() >= 9748, "incomplete trial primes");
    compare(axes, primes);
    std::vector<Index> factors(four(count), 0);
    Search search;
    size_t hits = 0, excluded = 0;
    auto start = Clock::now();
    for (Word prime : primes) {
        Powers powers = fermat_powers(axes, prime);
        search.join(powers, prime, [&](Index pair, Index k, Index l) {
            const Index slot = rank(pair, k, l);
            ++hits;
            if (!factors[slot]) {
                factors[slot] = (prime-1)/(2*length);
                ++excluded;
            }
        });
    }
    std::cerr << "sieve " << seconds(start) << ' ' << hits << ' ' << excluded << '\n';
    start = Clock::now();
    require(verify(axes, factors) == excluded, "wrong exclusion count");
    std::cerr << "verify " << seconds(start) << '\n';
    std::cout.write(reinterpret_cast<const char*>(factors.data()), factors.size()*sizeof(Index));
    require(bool(std::cout), "failed to write factors");
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
