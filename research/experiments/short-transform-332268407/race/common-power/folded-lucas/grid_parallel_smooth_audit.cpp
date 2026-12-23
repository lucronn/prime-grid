// Independently count the new grid by vetoing all prime divisors above 65536.
// Segment odd primes up to max(6d+1). No small-prime stripping of the labels.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <ctime>
#include <vector>

using Wide = int64_t;
constexpr int end_d = 1 << 27;
constexpr int end_prime = 6*end_d;
constexpr int segment_size = 1 << 18;

// Count nonempty multisets of primes whose product is at most n. For each
// first prime, recurse only when another prime at least as large can follow.
static Wide products(Wide n, int first, const std::vector<int>& primes,
                     const std::vector<int>& prefix) {
    Wide total = prefix[std::min<Wide>(n, 65536)]-first;
    for (int i = first; i < int(primes.size()); ++i) {
        Wide p = primes[i];
        if (p*p > n) break;
        total += products(n/p, i, primes, prefix);
    }
    return total;
}

static void check_extension() {
    auto start = std::clock();
    std::vector<int> primes, prefix(65537);
    std::vector<bool> composite(65537);
    for (int p = 2; p <= 65536; ++p) {
        if (!composite[p]) {
            if (p >= 5) primes.push_back(p);
            for (Wide j = Wide(p)*p; j <= 65536; j += p) composite[j] = true;
        }
        prefix[p] = int(primes.size());
    }
    for (int exponent : {32, 33}) {
        Wide total = products((Wide(1)<<exponent)-1, 0, primes, prefix)
                   - products(288, 0, primes, prefix);
        assert(total == (exponent == 32 ? 386203538 : 694031743));
        std::printf("Smooth products from 289 through 2^%d-1: %lld\n",
                    exponent, static_cast<long long>(total));
    }
    std::printf("Smooth recursion CPU s %.4f\n", double(std::clock()-start)/CLOCKS_PER_SEC);
}

int main() {
    check_extension();
    auto start = std::clock();
    std::vector<bool> veto(end_d);
    std::vector<int> small;
    std::vector<bool> composite(32768);
    for (int p = 3; p*p < end_prime; p += 2) {
        if (composite[p]) continue;
        small.push_back(p);
        for (int j = p*p; j < int(composite.size()); j += 2*p)
            composite[j] = true;
    }
    std::vector<uint8_t> marked(segment_size);
    int prime_count = 0;
    for (int low = 65537; low < end_prime; low += 2*segment_size) {
        int high = std::min(end_prime, low+2*segment_size);
        std::fill(marked.begin(), marked.end(), 0);
        for (int p : small) {
            if (p*p >= high) break;
            int multiple = std::max(p*p, (low+p-1)/p*p);
            if (!(multiple & 1)) multiple += p;
            for (int j = (multiple-low)/2; j < segment_size; j += p)
                marked[j] = 1;
        }
        for (int p = low; p < high; p += 2) {
            if (marked[(p-low)/2]) continue;
            ++prime_count;
            for (int d = p; d < end_d; d += 2*p) veto[d] = true;
            // p is its own inverse mod 6. Write 6d+1=p*(p%6+6j).
            Wide d0 = (Wide(p)*(p%6)-1)/6;
            assert((6*d0+1)%p == 0);
            for (Wide d = d0; d < end_d; d += p) veto[d] = true;
        }
    }
    int positive = 0, negative = 0, largest = 0;
    for (int d = 1; d < end_d; d += 2) {
        if (d%3 == 0 || veto[d]) continue;
        if (d%6 == 1) ++positive;
        else ++negative;
        largest = d;
    }
    assert(positive == 3362351 && negative == 3361204 && largest == 134217713);
    std::printf("Large primes %d, residues %d %d, total %d, maximum d %d, CPU s %.4f\n",
                prime_count, positive, negative, positive+negative, largest,
                double(std::clock()-start)/CLOCKS_PER_SEC);
}
