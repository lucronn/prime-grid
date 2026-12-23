// Count odd s with 1 + 4s² dividing the odd LCM through N by capped division.
// Also count the subset where every prime dividing s is at most N.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <ctime>
#include <iostream>
#include <vector>

using std::uint32_t;
using std::uint64_t;
constexpr uint32_t limit = 200'000'000;
constexpr uint32_t N = 10'000'000;
constexpr uint32_t batch_size = 1 << 19;

static uint32_t power_mod(uint64_t base, uint32_t exponent, uint32_t p) {
    uint64_t result = 1;
    while (exponent) {
        if (exponent & 1) result = result * base % p;
        base = base * base % p;
        exponent >>= 1;
    }
    return result;
}

// next is a global index i, where s = 2i + 1. Carry it across batches.
struct Progression {
    uint32_t next;
    uint32_t p;
    uint32_t max_power = 0;
};

struct Count {
    uint64_t labels = 0;
    uint64_t sum = 0;
    uint32_t six_millionth = 0;
    uint32_t last = 0;

    void add(uint32_t s) {
        ++labels;
        sum += s;
        if (labels == 6'000'000) six_millionth = s;
        last = s;
    }

    void report(const char* tag) const {
        std::cout << tag << " count=" << labels << " sum=" << sum
                  << " 6M=" << six_millionth << " last=" << last << '\n';
    }
};

int main() {
    std::vector<Progression> norm_roots, odd_multiples;
    std::vector<bool> composite(N + 1);
    for (uint32_t p = 3; p <= N; p += 2) {
        if (composite[p]) continue;
        if (uint64_t(p) * p <= N) {
            for (uint32_t j = p * p; j <= N; j += 2 * p) composite[j] = true;
        }
        if (uint64_t(p) * p <= limit) odd_multiples.push_back({(p - 1) / 2, p});

        // Only primes 1 mod 4 can divide 1 + (4i + 2)². Find a nontrivial
        // fourth root of unity r, then solve 4i + 2 = ±r mod p.
        if (p % 4 != 1) continue;
        uint32_t r = 1;
        for (uint32_t base = 2; r == 1 || r == p - 1; ++base) {
            r = power_mod(base, (p - 1) / 4, p);
        }
        assert(uint64_t(r) * r % p == p - 1);
        uint32_t top = p;
        while (top <= N / p) top *= p;
        const uint32_t inverse_four = (3 * p + 1) / 4;
        for (uint32_t root : {r, p - r}) {
            const uint32_t i = uint64_t(root + p - 2) * inverse_four % p;
            assert((uint64_t(4 * i + 2) * (4 * i + 2) + 1) % p == 0);
            norm_roots.push_back({i, p, top});
        }
    }

    std::vector<uint64_t> norm_remainder(batch_size);
    std::vector<uint32_t> s_remainder(batch_size);
    Count all, smooth;
    for (uint32_t start = 0; start < limit / 2; start += batch_size) {
        const uint32_t stop = std::min(start + batch_size, limit / 2);
        for (uint32_t i = start; i < stop; ++i) {
            const uint64_t s = 2 * i + 1;
            norm_remainder[i - start] = 1 + 4 * s * s;
            s_remainder[i - start] = s;
        }

        // Divide once at each root, then stop at the LCM's multiplicity.
        // Any excess power or prime above N leaves a remainder greater than 1.
        for (auto& seq : norm_roots) {
            for (; seq.next < stop; seq.next += seq.p) {
                auto& value = norm_remainder[seq.next - start];
                value /= seq.p;
                uint32_t removed = seq.p;
                while (removed < seq.max_power && value % seq.p == 0) {
                    value /= seq.p;
                    removed *= seq.p;
                }
            }
        }

        // Remove all factors through sqrt(limit). What remains of s is
        // either 1 or a single prime, so a comparison with N suffices.
        for (auto& seq : odd_multiples) {
            for (; seq.next < stop; seq.next += seq.p) {
                auto& value = s_remainder[seq.next - start];
                do {
                    value /= seq.p;
                } while (value % seq.p == 0);
            }
        }
        for (uint32_t i = start; i < stop; ++i) {
            if (norm_remainder[i - start] != 1) continue;
            const uint32_t s = 2 * i + 1;
            all.add(s);
            if (s_remainder[i - start] <= N) smooth.add(s);
        }
    }
    all.report("all");
    smooth.report("smooth");
    assert(all.labels == 14'133'865 && all.sum == 1'239'330'960'667'161);
    assert(all.six_millionth == 66'743'267 && all.last == 199'999'973);
    assert(smooth.labels == 11'665'336 && smooth.sum == 976'461'670'186'450);
    assert(smooth.six_millionth == 79'305'961 && smooth.last == 199'999'973);
    std::cout << "CPU seconds: " << double(std::clock()) / CLOCKS_PER_SEC << '\n';
}
