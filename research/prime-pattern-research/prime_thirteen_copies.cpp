// Each set bit is a possible start. Reject only a proven nonsquare
// at a prime divisor of the corresponding row, even when the row is prime.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>

using Word = std::uint64_t;
constexpr int step = 30030;

struct Sieve {
    int prime;
    std::vector<Word> mask;
};

int main() {
    Word low, high;
    int count, wheel;
    std::cin >> low >> high >> count >> wheel;
    assert(low && low <= high && high <= 100000000000000ULL);
    Word period = step * 4;
    std::vector<Word> starts(count);
    for (auto &a : starts) {
        std::cin >> a;
        assert(a && a < period);
    }
    std::vector<Sieve> screens;
    int p, rows;
    while (std::cin >> p >> rows) {
        assert(p > 13 && p <= 4093 && period % p);
        std::vector<bool> allowed(p, true);
        for (int i = 0; i < 13; ++i) {
            if (rows & (1 << i)) allowed[(p - step*i % p) % p] = false;
        }
        if (wheel) {
            assert(screens.empty() && p <= 29);
            std::vector<Word> next;
            for (int j = 0; j < p; ++j) {
                for (Word a : starts) {
                    Word b = a + j * period;
                    if (allowed[b % p]) next.push_back(b);
                }
            }
            starts.swap(next);
            period *= p;
            --wheel;
            continue;
        }

        // Translate each prime's allowed starts into successive 64-bit batches.
        std::vector<Word> mask(p);
        for (int bit = 0; bit < 64; ++bit) {
            int offset = (bit * period) % p;
            for (int i = 0; i < p; ++i)
                if (allowed[(i + offset) % p]) mask[i] |= Word(1) << bit;
        }
        screens.push_back({p, std::move(mask)});
    }
    assert(!wheel && !screens.empty() && std::is_sorted(starts.begin(), starts.end()));
    Word checked = 0, survived = 0;
    for (Word base = low / period * period; base <= high; base += 64 * period) {
        for (Word a : starts) {
            const Word first = a + base;
            if (first > high) break;
            Word bits = ~Word(0);
            if (first < low) bits &= ~Word(1);
            if (first + 63*period > high)
                bits &= ~Word(0) >> (63 - (high - first)/period);
            checked += __builtin_popcountll(bits);
            for (const auto &screen : screens) {
                bits &= screen.mask[first % screen.prime];
                if (!bits) break;
            }
            while (bits) {
                std::cout << first + period * __builtin_ctzll(bits) << '\n';
                bits &= bits - 1;
                ++survived;
            }
        }
    }
    std::cerr << "Wheel modulus, starts after wheel, final survivors "
              << period << ' ' << checked << ' ' << survived << '\n';
}
