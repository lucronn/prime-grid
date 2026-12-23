// Independent short-period scan using a sieve of h-divisors, without factoring k.
// Prints tentative hits only. The Python driver checks primality and exact order.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <vector>

using u64 = std::uint64_t;
using u128 = unsigned __int128;

constexpr int cap = 8267;
constexpr int block = 16384;
constexpr int first = 536838145 / 6250 + 1;

// 2^28 < q < 2^40. Truncating the product at 24 bits and using the
// reciprocal below underestimates the exact quotient by less than
// 1 + 2^24/q + 2^56/2^64 < 2. One subtraction therefore suffices.
struct Residues {
    u64 q;
    u64 reciprocal;

    explicit Residues(u64 q) : q(q), reciprocal((u128(1) << 88) / q) {}

    u64 multiply(u64 a, u64 b) const {
        u128 product = u128(a) * b;
        u64 high = u64(product >> 24);
        u64 quotient = u64((u128(high) * reciprocal) >> 64);
        u64 remainder = u64(product) - quotient * q;
        return remainder >= q ? remainder - q : remainder;
    }

    u64 power(u64 a, int exponent) const {
        u64 value = a;
        int top = 31 - __builtin_clz(unsigned(exponent));
        for (int i = top - 1; i >= 0; --i) {
            value = multiply(value, value);
            if ((exponent >> i) & 1) value = multiply(value, a);
        }
        return value;
    }

    int period(const std::vector<std::uint16_t>& divisors) const {
        u64 powers[14];
        powers[0] = power(u64(1) << 25, 250);
        int limit = 31 - __builtin_clz(unsigned(divisors.back()));
        for (int i = 1; i <= limit; ++i)
            powers[i] = multiply(powers[i - 1], powers[i - 1]);
        for (unsigned h : divisors) {
            u64 value = powers[__builtin_ctz(h)];
            for (unsigned bits = h & (h - 1); bits; bits &= bits - 1)
                value = multiply(value, powers[__builtin_ctz(bits)]);
            if (value == 1 && power(5, int(3125 * h)) == 1)
                return int(h);
        }
        return 0;
    }
};

// Cyclic wheel masks discard some composites. No primality assumption is
// made about the remaining candidates.
struct Wheel {
    std::vector<u64> masks;
    int phase;

    explicit Wheel(int p) : masks(p, ~u64(0)), phase(first % p) {
        for (int i = 0; i < p; ++i)
            for (int bit = 0; bit < 64; ++bit)
                if ((6250 * (i + bit) + 1) % p == 0)
                    masks[i] &= ~(u64(1) << bit);
    }

    void apply(std::array<u64, block / 64>& allowed) {
        int p = int(masks.size());
        int step = 64 % p;
        for (u64& group : allowed) {
            group &= masks[phase];
            phase += step;
            if (phase >= p) phase -= p;
        }
    }
};

int main(int argc, char** argv) {
    std::clock_t start_time = std::clock();
    if (argc != 2) return 2;
    u64 upper = std::strtoull(argv[1], nullptr, 10);
    if (upper <= 536838145 || upper > 1000000000000ULL) return 2;
    int last = int((upper - 1) / 6250);

    std::vector<Wheel> wheels;
    for (int p = 3; p < 1000; p += 2) {
        bool prime = p != 5;
        for (int d = 3; d * d <= p; d += 2)
            if (p % d == 0) prime = false;
        if (prime) wheels.emplace_back(p);
    }

    std::array<u64, block / 64> allowed;
    std::vector<std::vector<std::uint16_t>> divisors(block);
    std::array<int, cap + 1> offsets{};
    for (int h = 1; h <= cap; ++h) offsets[h] = (h - first % h) % h;
    u64 tested = 0, pairs = 0, hits = 0;
    for (int base = first; base <= last; base += block) {
        allowed.fill(~u64(0));
        for (auto& wheel : wheels) wheel.apply(allowed);
        for (int h = 1; h <= cap; ++h) {
            int index = offsets[h];
            for (; index < block; index += h)
                divisors[index].push_back(std::uint16_t(h));
            offsets[h] = index - block;
        }
        int count = std::min(block, last - base + 1);
        for (int index = 0; index < count; ++index) {
            auto& list = divisors[index];
            if ((allowed[index / 64] >> (index % 64)) & 1) {
                ++tested;
                pairs += list.size();
                u64 q = u64(base + index) * 6250 + 1;
                int period = Residues(q).period(list);
                if (period) {
                    ++hits;
                    std::printf("%llu %d\n", (unsigned long long)q, period);
                }
            }
            list.clear();
        }
    }
    std::fprintf(stderr, "Candidates %llu, divisors %llu, tentative hits %llu, CPU %.3f s\n",
        (unsigned long long)tested, (unsigned long long)pairs,
        (unsigned long long)hits, double(std::clock() - start_time) / CLOCKS_PER_SEC);
}
