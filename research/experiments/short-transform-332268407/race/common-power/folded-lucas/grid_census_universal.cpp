// Assign each cyclotomic factor to the first input in the supplied order.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <vector>

namespace {
using U = std::uint32_t;

struct Index {
    U d;
    U phi;
};

std::vector<U> small_primes(U limit) {
    std::vector<bool> composite(limit + 1);
    std::vector<U> primes;
    for (U q = 2; q <= limit; ++q) {
        if (composite[q]) continue;
        primes.push_back(q);
        for (U i = q*q; i <= limit; i += q) composite[i] = true;
    }
    return primes;
}

void append_powers(std::vector<Index>& divisors, U& remaining, U q) {
    const auto count = divisors.size();
    U power = 1;
    do {
        remaining /= q;
        power *= q;
        const U phi = power - power/q;
        for (std::size_t i = 0; i < count; ++i) {
            const auto old = divisors[i];
            divisors.push_back({old.d*power, old.phi*phi});
        }
    } while (remaining % q == 0);
}
}

// For each h=(p-1)/2 compute the sum of 2*phi(d) and the number of
// indices d|h that were unseen at earlier inputs. Both outputs fit in U.
extern "C" void increments(const U* labels, std::size_t length,
                           U* mass, U* terms, U* bands) {
    U largest = *std::max_element(labels, labels+length);
    assert(largest < 1000000000);
    std::vector<bool> covered(largest/2+1);
    const auto primes = small_primes(22361);
    std::vector<Index> divisors;
    for (std::size_t i = 0; i < length; ++i) {
        assert(labels[i] >= 3 && (labels[i] & 1));
        U remaining = labels[i]/2;
        divisors.assign(1, {1, 1});
        for (U q : primes) {
            if (q*q > remaining) break;
            if (remaining % q == 0) append_powers(divisors, remaining, q);
        }
        if (remaining > 1) append_powers(divisors, remaining, remaining);
        U value = 0, count = 0, total = 0, hits = 0;
        for (auto entry : divisors) {
            total += 2*entry.phi;
            // Bucket j includes 2^j < d <= 2^(j+1).
            if (entry.d > 1) hits |= U(1) << (31-__builtin_clz(entry.d-1));
            if (covered[entry.d]) continue;
            covered[entry.d] = true;
            value += 2*entry.phi;
            ++count;
        }
        assert(total == labels[i]-1);
        mass[i] = value;
        terms[i] = count;
        bands[i] = hits;
    }
}
