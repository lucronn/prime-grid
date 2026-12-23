// Search for a second line from one saved prime. Each bit represents
// a spacing multiplier k, and all twelve new numbers must pass each test.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <utility>
#include <vector>

using Word = std::uint64_t;
constexpr int gap = 30030;
constexpr int cutoff = 719;

struct Filter {
    int prime;
    std::vector<Word> masks;
};

bool prime(int n) {
    for (int d = 2; d*d <= n; ++d)
        if (n % d == 0) return false;
    return n >= 2;
}

std::vector<int> forbidden(int anchor, int q) {
    std::vector<int> bad;
    for (int j = 1; j <= 12; ++j) {
        int stride = (gap*j) % q;
        int r = 0;
        while ((anchor + stride*r) % q != 0) ++r;
        assert(r < q);
        bad.push_back(r);
    }
    std::sort(bad.begin(), bad.end());
    assert(std::adjacent_find(bad.begin(), bad.end()) == bad.end());
    return bad;
}

int main(int argc, char** argv) {
    assert(argc == 4);
    Word upper = std::strtoull(argv[1], nullptr, 10);
    int index = std::atoi(argv[2]);
    Word lower = std::strtoull(argv[3], nullptr, 10);
    assert(index >= 0 && index < 13 && lower >= 1 && lower <= upper && upper <= 50000000000ULL);
    int anchor = 14933623 + gap*index;
    assert(prime(anchor));

    int period = 1;
    std::vector<int> wheel{0};
    std::vector<Filter> filters;
    for (int q = 17; q <= cutoff; ++q) {
        if (!prime(q)) continue;
        auto reject = forbidden(anchor, q);
        if (q <= 31) {
            std::vector<bool> keep(q, true);
            for (int r : reject) keep[r] = false;
            std::vector<int> next;
            for (int m = 0; m < q; ++m) {
                for (int r : wheel) {
                    int k = r + m*period;
                    if (keep[k % q]) next.push_back(k);
                }
            }
            assert(next.size() == wheel.size()*(q-12));
            wheel.swap(next);
            period *= q;
        } else {
            // A reject at residue r in lane b disallows the word
            // starting at r - b*period modulo q.
            Filter filter{q, std::vector<Word>(q, ~Word(0))};
            for (int b = 0; b < 64; ++b) {
                int shift = (b*period) % q;
                for (int r : reject)
                    filter.masks[(q+r-shift) % q] &= ~(Word(1) << b);
            }
            filters.push_back(std::move(filter));
        }
    }
    assert(period == 6678671 && wheel.size() == 124355);
    std::vector<Word> hits;
    for (Word group = lower/period*period; group <= upper; group += 64*Word(period)) {
        for (int r : wheel) {
            Word first = group + r;
            if (first > upper) break;
            Word count = std::min<Word>(64, (upper-first)/period + 1);
            Word bits = ~Word(0) >> (64-count);
            if (first < lower) bits &= ~Word(1);
            for (const auto& filter : filters) {
                bits &= filter.masks[first % filter.prime];
                if (!bits) break;
            }
            while (bits) {
                int lane = __builtin_ctzll(bits);
                hits.push_back(first + Word(period)*lane);
                bits &= bits-1;
            }
        }
    }
    if (!hits.empty() && std::fwrite(hits.data(), sizeof(Word), hits.size(), stdout) != hits.size())
        return 1;
    return std::fflush(stdout) == 0 ? 0 : 1;
}
