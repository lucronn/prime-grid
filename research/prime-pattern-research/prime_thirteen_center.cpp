// Find the first cube-sum modulus revealing the center, and the first
// that determines the three power sums of a subset of the thirteen.
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <set>
#include <vector>

#ifdef NDEBUG
#error Keep the checks enabled
#endif

namespace {
using I = __int128;
constexpr int size = 1 << 13, middle = 1 << 6;
constexpr int cap = 1000000;
using Totals = std::array<I, 3>;

struct Bucket {
    int modulus = 0;
    int mask = 0;
};

struct Census {
    std::array<Totals, size> sums{};
    std::array<int, size> residue{};
    std::vector<Bucket> seen = std::vector<Bucket>(cap);
    int center_min = 0, totals_min = 0;
    std::int64_t visits = 0;

    Census() {
        std::set<Totals> classes;
        for (int mask = 0; mask < size; ++mask) {
            if (mask) {
                const int low = mask & -mask;
                const I p = 14933623 + 30030*__builtin_ctz(low);
                sums[mask] = sums[mask-low];
                I term = 1;
                for (auto &s : sums[mask]) s += (term *= p);
            }
            classes.insert(sums[mask]);
        }
        assert(classes.size() == 8128);
    }

    void try_modulus(int m) {
        for (int bit = 1; bit < size; bit *= 2)
            residue[bit] = int(sums[bit][2] % m);
        bool center_ok = true, totals_ok = true;
        for (int mask = 0; mask < size; ++mask) {
            ++visits;
            int low = mask & -mask;
            int r = residue[mask-low]+residue[low];
            if (r >= m) r -= m;
            residue[mask] = r;
            Bucket &entry = seen[r];
            if (entry.modulus != m) {
                entry = {m,mask};
                continue;
            }
            if (sums[entry.mask] == sums[mask]) {
                assert(!((entry.mask^mask) & middle));
                continue;
            }
            totals_ok = false;
            if ((entry.mask^mask) & middle) center_ok = false;
            if (center_min || !center_ok) return;
        }
        if (!center_min && center_ok) center_min = m;
        if (totals_ok) totals_min = m;
    }
};
} // namespace

int main() {
    Census test;
    for (int m = 1; m <= cap && !test.totals_min; ++m) test.try_modulus(m);
    assert(test.center_min && test.totals_min);
    std::cout << "Center " << test.center_min << " three totals " << test.totals_min
              << " masks visited " << test.visits << '\n';
}
