// One matched pair of subset products supplies a certified divisor of a label.
// The right factor is indexed by its complement, avoiding modular inverses.
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <vector>

using u16 = std::uint16_t;
using u32 = std::uint32_t;
using u64 = std::uint64_t;
using Wide = unsigned __int128;

constexpr u32 exponent = 332192816;
constexpr unsigned half = 13;
constexpr u32 side = 1u << half;
constexpr u32 length = side*side;
constexpr u32 max_limit = 1u << 22;
constexpr u32 buckets = 1u << 16;
using Multipliers = std::array<Wide, 2*half>;
using Table = std::array<u32, side>;
using Bitmap = std::vector<std::uint8_t>;

static u32 power_of_two(u32 p) {
    u64 x = 2, y = 1;
    for (u32 e = exponent; e; e >>= 1) {
        if (e & 1) y = y*x % p;
        x = x*x % p;
    }
    return u32(y);
}

static void extend(Table& values, u32 size, u32 a, u32 p) {
    // The fixed-point approximation to a/p underestimates floor(x*a/p)
    // by at most one. The two low products may wrap, their difference fits.
    const u32 reciprocal = u32((u64(a) << 32) / p);
    for (u32 i = 0; i < size; ++i) {
        const u32 x = values[i];
        const u32 q = u32((u64(x)*reciprocal) >> 32);
        const u32 rem = x*a - q*p;
        values[i+size] = rem >= p ? rem-p : rem;
    }
}

static u64 mark(u32 p, const Multipliers& factors, Bitmap& live) {
    Table right, left;
    right[0] = 1;
    for (unsigned i = 0; i < half; ++i)
        extend(right, 1u << i, u32(factors[i+half] % p), p);
    const u32 full = right.back();
    if (!full) throw std::logic_error("multiplier shares a trial factor");
    left[0] = p - u32(u64(power_of_two(p))*full % p);
    for (unsigned i = 0; i < half; ++i)
        extend(left, 1u << i, u32(factors[i] % p), p);

    // A zero link ends a chain. Every member is checked at full precision.
    std::array<u16, buckets> head{};
    std::array<u16, side+1> next;
    for (u32 j = 0; j < side; ++j) {
        auto& link = head[right[j] & (buckets-1)];
        next[j+1] = link;
        link = u16(j+1);
    }
    u64 hits = 0;
    for (u32 i = 0; i < side; ++i) {
        const u32 target = left[i];
        for (u16 link = head[target & (buckets-1)]; link; link = next[link]) {
            if (right[link-1] != target) continue;
            const u32 label = i + ((side-link) << half);
            live[label >> 3] &= std::uint8_t(~(1u << (label & 7)));
            ++hits;
        }
    }
    return hits;
}

static u32 population(const Bitmap& live) {
    u32 total = 0;
    for (auto b : live) total += __builtin_popcount(b);
    return total;
}

int main(int argc, char** argv) {
    if (argc != 2) return 2;
    const auto limit = std::stoul(argv[1]);
    if (limit < 13 || limit > max_limit) return 2;
    Multipliers factors;
    for (auto& factor : factors) {
        u64 high, low;
        if (!(std::cin >> high >> low)) return 2;
        factor = (Wide(high) << 64) | low;
    }
    std::vector<bool> composite(limit+1);
    for (u32 p = 2; p*p <= limit; ++p)
        if (!composite[p])
            for (u32 i = p*p; i <= limit; i += p) composite[i] = true;

    Bitmap live(length/8, 255);
    const auto start = std::chrono::steady_clock::now();
    u64 incidences = 0;
    u32 trials = 0;
    for (u32 p = 13; p <= limit; ++p) {
        if (!composite[p]) {
            incidences += mark(p, factors, live);
            ++trials;
        }
        if (p == 1619 || p == 65536 || p == 1048576 || p == limit) {
            const auto elapsed = std::chrono::steady_clock::now() - start;
            std::cerr << p << " " << trials << " " << incidences << " "
                      << population(live) << " "
                      << std::chrono::duration<double>(elapsed).count() << "\n";
        }
    }
    std::cout.write(reinterpret_cast<const char*>(live.data()), live.size());
    return std::cout ? 0 : 1;
}
