// Screen contiguous odd pivot values, 64 per word. Every mark exceeds 719.
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <vector>

using Word = std::uint64_t;
constexpr int first = 7 * 30030 + 7;
constexpr int last = 616908199;
constexpr Word steps[] = {363836195652930, 445167407594910};

struct Filter {
    int q;
    std::vector<Word> valid;
};

bool prime(int q) {
    for (int d = 2; d*d <= q; ++d)
        if (q % d == 0) return false;
    return q > 1;
}

int main() {
    static_assert(first % 2 == 1 && last % 2 == 1);
    std::vector<Filter> filters;
    for (int q = 3; q <= 719; q += 2) {
        if (!prime(q)) continue;
        std::vector<bool> ok(q, true);
        for (Word step : steps) {
            for (int col : {9, 13}) {
                for (int row : {2, col == 9 ? 11 : 9}) {
                    Word offset = (row - 1)*step + (col - 8)*30030;
                    ok[(q - offset % q) % q] = false;
                }
            }
        }
        Filter test{q, std::vector<Word>(q, 0)};
        for (int r = 0; r < q; ++r)
            for (int b = 0; b < 64; ++b)
                if (ok[(r + 2*b) % q]) test.valid[r] |= Word(1) << b;
        filters.push_back(std::move(test));
    }
    std::vector<std::uint32_t> hits;
    for (int base = first; base <= last; base += 128) {
        Word keep = ~Word(0);
        if (base + 126 > last) keep >>= 63 - (last - base)/2;
        for (const auto& test : filters) {
            keep &= test.valid[base % test.q];
            if (!keep) break;
        }
        while (keep) {
            hits.push_back(base + 2*__builtin_ctzll(keep));
            keep &= keep - 1;
        }
    }
    if (std::fwrite(hits.data(), sizeof(hits.front()), hits.size(), stdout) != hits.size())
        return 1;
    return std::fflush(stdout) == 0 ? 0 : 1;
}
