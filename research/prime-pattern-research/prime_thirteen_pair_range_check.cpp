// Independent row-first count. Sieve consecutive odd numbers, form
// horizontal pairs first, then add the 13 rows. No wheel reduction.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>

#ifdef NDEBUG
#error Enable assertion checks
#endif

int main(int argc, char** argv) {
    assert(argc == 2);
    using Wide = std::int64_t;
    const Wide upper = std::stoll(argv[1]);
    assert(upper > 360372 && upper <= (Wide(1)<<36));
    constexpr int stride = 15015, chunk = 1<<20;
    constexpr int padding = 12*stride+6;
    std::vector<int> primes;
    for (int p = 3; Wide(p)*p <= upper; p += 2) {
        int q = 3;
        while (q*q <= p && p%q) q += 2;
        if (q*q > p) primes.push_back(p);
    }
    std::vector<unsigned char> odd(chunk+padding), total(chunk+3);
    Wide last = upper-360366;
    for (Wide start = 1; start+5 <= last; start += 2*chunk) {
        std::fill(odd.begin(),odd.end(),1);
        if (start == 1) odd[0] = 0;
        for (int p : primes) {
            if (Wide(p)*p >= start+2*Wide(odd.size())) break;
            Wide n = std::max(Wide(p)*p,((start+p-1)/p)*p);
            if (n%2 == 0) n += p;
            for (int j = (n-start)/2; j < int(odd.size()); j += p) odd[j] = 0;
        }
        std::fill(total.begin(),total.end(),0);
        for (int row = 0; row < 13; ++row) {
            auto values = odd.data()+row*stride;
            for (int j = 0; j < chunk+3; ++j) total[j] += values[j] & values[j+3];
        }
        for (int j = 0; j < chunk; ++j) {
            int even = total[j]+total[j+1]+total[j+2];
            int odd_center = even+total[j+3];
            if (odd_center < 13) continue;
            // For center x+5 the leftmost odd number x begins one
            // of three possible pairs. At x+6 it begins one of four.
            // The only even prime forms no gap-six pair.
            Wide x = start+2*j;
            if (x+5 >= 7 && x+5 <= last && even >= 13) std::cout << x+5 << ' ' << even << '\n';
            if (x+6 <= last) std::cout << x+6 << ' ' << odd_center << '\n';
        }
    }
}
