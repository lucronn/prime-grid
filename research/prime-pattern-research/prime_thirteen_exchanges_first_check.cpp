// clang++ -O3 -std=c++17 prime_thirteen_exchanges_first_check.cpp -o /tmp/first-check
// /tmp/first-check H  prints sorted "first step" for every 13-prime progression
// ending at or below H with positive step divisible by 49. H <= 2^33.
#include <algorithm>
#include <cassert>
#include <charconv>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <ctime>
#include <numeric>
#include <utility>
#include <vector>

#ifdef NDEBUG
#error Keep assertions enabled
#endif

namespace {
using U = std::uint64_t;
using Hits = std::vector<std::pair<U, U>>;
constexpr int spacing = 98;
constexpr int period = 3*5*11*13;
constexpr int width = spacing*period;  // 210210
constexpr int words = 960/64;          // phi(2145)/64
constexpr int block_size = 128*period;
constexpr U maximum = U(1) << 33;

std::vector<int> divisors(U high) {
    std::vector<bool> composite(92682);
    assert(U(composite.size())*composite.size() > maximum);
    std::vector<int> primes;
    for (int p=2; U(p)*p<=high; ++p) {
        if (composite[p]) continue;
        primes.push_back(p);
        for (U j=U(p)*p; j<composite.size(); j+=p) composite[j] = true;
    }
    return primes;
}

bool prime(U n, const std::vector<int>& primes) {
    for (int p : primes) {
        if (U(p)*p > n) break;
        if (n % p == 0) return false;
    }
    return n >= 2;
}

bool all_prime(U first, U step, const std::vector<int>& primes) {
    for (int row=12; row>=0; --row)
        if (!prime(first+row*step, primes)) return false;
    return true;
}

struct Strike {
    int p;
    int next;
};

// Sieve the contiguous q indices of n=b+98q. For p not dividing 98,
// the first crossed-out term is p*k with k>=p and p*k=b mod 98.
std::vector<Strike> first_strikes(int b, const std::vector<int>& primes) {
    std::vector<Strike> strikes;
    for (int p : primes) {
        if (width % p == 0) continue;  // already excluded by the column list
        int k=p;
        while ((U(p)*k) % spacing != U(b)) ++k;
        assert(k-p < spacing);
        strikes.push_back({p, int((U(p)*k-b)/spacing)});
    }
    return strikes;
}

std::vector<U> sieve(int b, int count, const std::vector<int>& columns,
                     const std::vector<int>& primes) {
    std::vector<U> data;
    data.reserve(((count+period-1)/period)*words);
    auto strikes = first_strikes(b, primes);
    std::vector<unsigned char> live(block_size);
    for (int start=0; start<count; start+=block_size) {
        int length = std::min(block_size, count-start);
        int end = start+length;
        std::fill_n(live.begin(), length, 1);
        std::fill(live.begin()+length, live.end(), 0);
        if (start == 0 && b == 1) live[0] = 0;
        for (auto& strike : strikes) {
            int i = strike.next;
            for (; i<end; i+=strike.p) live[i-start] = 0;
            strike.next = i;
        }
        // Columns are offsets in the sieve. Pad the last partial row with zeros.
        for (int row=0; row<length; row+=period) {
            for (int bank=0; bank<words; ++bank) {
                U mask = 0;
                for (int bit=0; bit<64; ++bit)
                    mask |= U(live[row+columns[64*bank+bit]]) << bit;
                data.push_back(mask);
            }
        }
    }
    return data;
}

void scan(const std::vector<U>& data, int b, const std::vector<int>& columns,
          Hits& hits) {
    // Work backwards from each possible end. First intersect all seven
    // even-numbered terms, then the six odd-numbered terms in between.
    for (int gap=words; 12*gap<int(data.size()); gap+=words) {
        for (int end=int(data.size())-1; end>=12*gap; --end) {
            const U* last = data.data()+end;
            U mask = last[0] & last[-2*gap] & last[-4*gap] & last[-6*gap]
                   & last[-8*gap] & last[-10*gap] & last[-12*gap];
            if (!mask) continue;
            mask &= last[-gap] & last[-3*gap] & last[-5*gap] & last[-7*gap]
                  & last[-9*gap] & last[-11*gap];
            while (mask) {
                int index = 64*(end % words) + __builtin_ctzll(mask);
                U offset = columns[index] + U(period)*((end-12*gap)/words);
                hits.emplace_back(b+spacing*offset, U(width)*(gap/words));
                mask &= mask-1;
            }
        }
    }
}
}  // namespace

int main(int argc, char** argv) {
    if (argc != 2) return 2;
    U high;
    auto stop = argv[1]+std::strlen(argv[1]);
    auto parsed = std::from_chars(argv[1], stop, high);
    if (parsed.ec != std::errc() || parsed.ptr != stop || high > maximum) return 2;

    const auto primes = divisors(high);
    Hits hits;
    // Each prime below 13 must divide the step: otherwise a multiple among
    // the terms would have to be first and recur within the next twelve.
    // If 13 does not divide the step, the run must start at 13.
    int exceptional = 0;
    for (U step=width/13; 13+12*step<=high; step+=width/13) {
        if (step % 13 == 0) continue;
        ++exceptional;
        if (all_prime(13, step, primes)) hits.emplace_back(13, step);
    }

    std::clock_t sieve_time = 0, scan_time = 0;
    for (int b=1; b<spacing && U(b)<=high; b+=2) {
        if (b % 7 == 0) continue;
        std::vector<int> columns;
        for (int r=0; r<period; ++r)
            if (std::gcd(b+spacing*r, period) == 1) columns.push_back(r);
        assert(columns.size() == 64*words);
        auto start = std::clock();
        int count = int((high-b)/spacing)+1;
        auto data = sieve(b, count, columns, primes);
        auto middle = std::clock();
        scan(data, b, columns, hits);
        sieve_time += middle-start;
        scan_time += std::clock()-middle;
    }
    std::sort(hits.begin(), hits.end());
    assert(std::adjacent_find(hits.begin(), hits.end()) == hits.end());
    for (const auto& [first, step] : hits) {
        assert(first+12*step <= high && step % 49 == 0 && step > 0);
        assert(all_prime(first, step, primes));
        std::printf("%llu %llu\n", (unsigned long long)first, (unsigned long long)step);
    }
    std::fprintf(stderr, "Sieve %.3f scan %.3f CPU seconds, starts at 13 tested %d, hits %zu\n",
                 double(sieve_time)/CLOCKS_PER_SEC, double(scan_time)/CLOCKS_PER_SEC,
                 exceptional, hits.size());
    return std::fflush(stdout) == 0 ? 0 : 1;
}
