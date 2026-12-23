// Screen the signed quartics by matching two short lists of powers.
// All moduli are viewer primes below 2^30, so products fit in uint64_t.
#include <array>
#include <cassert>
#include <cstdint>

namespace {
using u64 = std::uint64_t;
constexpr int rows = 16295;
constexpr int width = 512;
constexpr int block = 6;
constexpr int groups = (rows + block - 1) / block;
constexpr int buckets = 8192;

u64 power(u64 base, int exponent, u64 q) {
    u64 result = 1;
    while (exponent) {
        if (exponent & 1) result = result * base % q;
        base = base * base % q;
        exponent >>= 1;
    }
    return result;
}

struct Entry {
    std::uint32_t key;
    std::uint32_t value;
    int previous;
};

struct Stats {
    u64 matches;
    u64 cancelled;
    u64 positive;
    u64 negative;
};

// If (5*T^2)^5 = 1, the two quartics have product zero except at 5*T^2 = 1.
int sign_bit(u64 t, u64 q) {
    const u64 r = 5 * t * t % q;
    if (r == 1) return 0;
    const u64 even = (r*r + 3*r + 1) % q;
    const u64 odd = 5*t*(r+1) % q;
    assert(odd && (even == odd || even + odd == q));
    return even == odd ? 2 : 1;
}

void screen(u64 q, const int* starts, const int* shifts, std::uint8_t* mask, Stats& stats) {
    // Left entries store X_j and 3125*X_j^10, using the first column
    // of each six-row block. A block step loses 13 or 14 powers of two.
    const u64 step = power(2, 625, q);
    const u64 inverse = power(step, q-2, q);
    const u64 ratio = power(5, 6*625, q) * power(inverse, 13, q) % q;
    const u64 jump[2] = {ratio, ratio*inverse % q};
    const u64 jump10[2] = {power(jump[0], 10, q), power(jump[1], 10, q)};
    u64 x = power(step, starts[0], q) * power(5, 312+625*5, q) % q;
    u64 key = 3125 * power(x, 10, q) % q;
    std::array<int, buckets> first;
    first.fill(-1);
    std::array<Entry, groups> entries;
    for (int j = 0; j < groups; ++j) {
        if (j) {
            const int choice = starts[block*(j-1)] - starts[block*j] - 13;
            assert(choice == 0 || choice == 1);
            x = x * jump[choice] % q;
            key = key * jump10[choice] % q;
        }
        int& head = first[key % buckets];
        entries[j] = {std::uint32_t(key), std::uint32_t(x), head};
        head = j;
    }

    // A right entry represents a relative row and column within any block.
    // Compare its inverse tenth power to every equal key, including repeats.
    const u64 key_step = power(inverse, 10, q);
    for (int u = 0; u < block; ++u) {
        const int lo = -shifts[u] - (u != 0);
        const int hi = width - 1 - shifts[u];
        u64 y = power(inverse, -lo, q) * power(5, 625*u, q) % q;
        u64 target = power(y, q-11, q);
        for (int v = lo; v <= hi; ++v) {
            for (int j = first[target % buckets]; j >= 0; j = entries[j].previous) {
                if (entries[j].key != target) continue;
                const int row = block*j + u;
                if (row >= rows) continue;
                const int col = v + starts[block*j] - starts[row];
                if (col < 0 || col >= width) continue;
                ++stats.matches;
                const int bit = sign_bit(entries[j].value * y % q, q);
                if (!bit) {
                    ++stats.cancelled;
                    continue;
                }
                auto& flags = mask[row*width + col];
                if (flags & bit) {
                    flags ^= bit;
                    if (bit == 1) ++stats.positive;
                    else ++stats.negative;
                }
            }
            y = y * step % q;
            target = target * key_step % q;
        }
    }
}
} // namespace

extern "C" void screen_pixels(const std::uint32_t* primes, int count, const int* starts,
                              const int* shifts, std::uint8_t* mask, Stats* stats) {
    static_assert(sizeof(Stats) == 4 * sizeof(u64));
    for (int row = 0; row < rows; ++row) {
        const int u = row % block;
        const int diff = starts[row-u] - starts[row] - shifts[u];
        assert(diff == 0 || (u && diff == 1));
    }
    for (int i = 0; i < count; ++i) {
        assert(primes[i] < (1u << 30) && primes[i] % 6250 == 1);
        screen(primes[i], starts, shifts, mask, stats[i]);
    }
}
