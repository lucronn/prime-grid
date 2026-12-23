// Compare normalized quadratic character vectors on the entire difference range.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <utility>
#include <vector>

constexpr unsigned last = 16259998;
constexpr unsigned wheel = 1u << 26;
constexpr int twist[] = {0, 1, 0, 3, 0, -3, 0, -1};

struct Character {
    int p;
    std::array<bool, 312> nonsquare;

    explicit Character(int prime) : p(prime) {
        nonsquare.fill(true);
        for (int i = 0; i < p; ++i) nonsquare[i*i % p] = false;
    }

    bool bit(int value) const {
        int index = value % p;
        assert(index != 0);
        if (index < 0) index += p;
        return nonsquare[index];
    }
};

int main() {
    std::vector<bool> composite(wheel/2);
    for (unsigned p = 3; p*p < wheel; p += 2) {
        if (!composite[p/2]) {
            for (unsigned x = p*p; x < wheel; x += 2*p) composite[x/2] = true;
        }
    }
    std::vector<Character> columns;
    for (unsigned p = 5; p <= 311; p += 2)
        if (!composite[p/2]) columns.emplace_back(p);
    assert(columns.size() <= 64);

    using Entry = std::pair<uint64_t, unsigned>;
    std::vector<Entry> entries;
    entries.reserve(1100000);
    entries.emplace_back(0, 1);
    unsigned count = 0, worst = 0, witness = 0, worst_small = 0, small_witness = 0;
    for (unsigned r = 4097; r < wheel; r += 2) {
        if (composite[r/2]) continue;
        int value = twist[r % 8]*int(r);
        assert((value-1) % 8 == 0);
        uint64_t mask = 0;
        unsigned i = 0;
        for (const auto& chi : columns) {
            if (chi.bit(value)) mask |= uint64_t(1) << (63-i);
            ++i;
            if (r > last && mask != 0) break;
        }
        if (r <= last) entries.emplace_back(mask, r);
        unsigned zeros = std::countl_zero(mask);
        if (r <= last && zeros > worst_small) {
            worst_small = zeros;
            small_witness = r;
        }
        if (r > 8192) {
            ++count;
            if (zeros > worst) {
                worst = zeros;
                witness = r;
            }
        }
    }
    assert(worst < columns.size() && worst_small < columns.size());
    assert(count == 3957809-1028);
    std::printf("Against 1 through K and Y: %u at %u, %u at %u, first primes %d %d, tested %u at Y\n",
                worst_small, small_witness, worst, witness,
                columns[worst_small].p, columns[worst].p, count);
    std::sort(entries.begin(), entries.end());
    unsigned longest = 0, left = 0, right = 0;
    for (size_t i = 1; i < entries.size(); ++i) {
        unsigned match = std::countl_zero(entries[i-1].first ^ entries[i].first);
        if (match > longest) {
            longest = match;
            left = entries[i-1].second;
            right = entries[i].second;
        }
    }
    std::printf("All %zu entries, %zu columns, longest match %u at %u %u\n",
                entries.size(), columns.size(), longest, left, right);
    assert(longest < columns.size());
    std::printf("First separating prime %d, previous %d\n", columns[longest].p, columns[longest-1].p);
}
