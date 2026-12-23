// Group all low addresses by their fourth-power residue. One high address
// discards a whole bucket on a missing prefix and checks only the rest.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <ctime>
#include <limits>
#include <sys/resource.h>

namespace {
constexpr int split = 13;
constexpr int lows = 1 << split;
constexpr int highs = 1 << (27 - split);
constexpr int buckets = 1 << 16;
constexpr uint16_t empty = 65535;
std::array<uint16_t, buckets> head;
std::array<uint16_t, lows> link;
std::array<uint32_t, lows> left;
std::array<uint32_t, highs> right;
std::array<uint8_t, lows * highs / 8> mask;

// x,y < p < 2^24. Floor(2^64/p) gives a quotient at most one short.
struct Field {
    uint32_t p;
    uint64_t reciprocal;

    uint32_t mul(uint32_t x, uint32_t y) const {
        uint64_t t = uint64_t(x) * y;
        uint64_t q = (__uint128_t(t) * reciprocal) >> 64;
        uint32_t r = t - p * q;
        return (r >= p) ? r - p : r;
    }

    void extend(uint32_t *row, int n, uint32_t factor) const {
        for (int j = 0; j < n; ++j)
            row[n + j] = mul(row[j], factor);
    }
};

void apply_prime(const uint32_t *data) {
    uint32_t p = data[0];
    Field field{p, std::numeric_limits<uint64_t>::max() / p};
    left[0] = data[1];
    right[0] = 1;
    for (int i = 0; i < split; ++i)
        field.extend(left.data(), 1 << i, data[2 + i]);
    for (int i = split; i < 27; ++i)
        field.extend(right.data(), 1 << (i - split), data[2 + i]);

    std::fill_n(head.begin(), std::min(p, uint32_t(buckets)), empty);
    for (int j = 0; j < lows; ++j) {
        uint16_t h = left[j] % buckets;
        link[j] = head[h];
        head[h] = j;
    }

    for (int i = 0; i < highs; ++i) {
        uint32_t target = right[i];
        for (int j = head[target % buckets]; j != empty; j = link[j]) {
            if (left[j] == target)
                mask[(i * lows + j) >> 3] &= ~(1u << (j & 7));
        }
    }
}
} // namespace

int main() {
    rlimit cpu{7, 8};
    if (setrlimit(RLIMIT_CPU, &cpu) != 0)
        return 1;
    mask.fill(255);
    std::array<uint32_t, 29> row;
    while (std::fread(row.data(), sizeof(row), 1, stdin) == 1) {
        if (row[0] == 0) {
            if (std::fwrite(mask.data(), 1, mask.size(), stdout) != mask.size())
                return 1;
            continue;
        }
        if (row[0] < 17 || row[0] >= (1u << 24))
            return 1;
        apply_prime(row.data());
    }
    std::fprintf(stderr, "Native CPU seconds %.3f\n", double(std::clock()) / CLOCKS_PER_SEC);
    return std::ferror(stdin) || std::ferror(stdout);
}
