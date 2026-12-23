// Independent trial division for the unit starts in the all-positive Jacobi classes.
// One inverse locates the only possible multiple of p in the thirteen rows.
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
#ifdef NDEBUG
#error Keep trial division checks enabled
#endif

using Word = std::uint64_t;
using Mask = unsigned __int128;
constexpr Word step = 30030;
constexpr Word low = (Word(1) << 63) - 1;

struct Prime {
    unsigned p;
    unsigned inverse;
    unsigned signs;
};

int main() {
    Word forced_low, forced_high;
    int count;
    std::cin >> forced_low >> forced_high >> count;
    const Mask forced = forced_low | (Mask(forced_high) << 63);
    std::array<std::vector<int>, 13> rows;
    std::array<unsigned, 66> gaps;
    for (int k = 0; k < 66; ++k) {
        int row, gap;
        std::cin >> row >> gap;
        assert(0 <= row && row < 13 && gap && -12 <= gap && gap <= 12);
        rows[row].push_back(k);
        gaps[k] = 1u << (12+gap);
    }
    std::vector<Prime> primes(count);
    for (auto& entry : primes) {
        std::cin >> entry.p >> entry.inverse >> entry.signs;
        assert(entry.p > 13 && (entry.inverse*step+1) % entry.p == 0);
    }
    assert(std::cin);
    Word start;
    while (std::cin >> start) {
        Mask lost = 0;
        for (auto [p, inverse, signs] : primes) {
            if (Word(p)*p > start+12*step) break;
            const Word row = (start*inverse) % p;
            if (row >= 13) continue;
            assert((start+row*step) % p == 0);
            for (int k : rows[row]) {
                if (!(signs & gaps[k])) lost |= Mask(1) << k;
            }
            if (lost & forced) break;
        }
        // A larger prime occurs only once. A negative sign there would
        // need another negative sign at a smaller prime, already tested.
        if (!(lost & forced))
            std::cout << start << ' ' << (Word(lost) & low) << ' ' << Word(lost >> 63) << '\n';
    }
    assert(std::cin.eof());
}
