// Count exact 151 by 151 tiles and complete square patches on both grids.
// The two halves are rotations of each other. Scan the positive half once.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <map>
#include <stdexcept>
#include <vector>

constexpr int width = 32767;
constexpr int mid = width / 2;
constexpr int last = (width * width + 1) / 2;
constexpr int block = 151;
constexpr int tiles = width / block;
using Bits = std::uint64_t;
constexpr int limit = 16;
using Columns = std::array<Bits, width>;
static_assert(block * tiles == width);
std::vector<bool> composite(last / 2 + 1);

void sieve() {
    composite[0] = true;
    for (int p = 3; p * p <= last; p += 2) {
        if (composite[p / 2]) continue;
        for (int k = p * p; k <= last; k += 2 * p) composite[k / 2] = true;
    }
}

template<bool spiral>
int distance(int x, int y) {
    if (!spiral) return y * width + x;
    // Each arm takes two edges of the ring. Start at (r,1-r), move
    // down the right edge then left along the bottom, ending at (-r,r).
    if (x + y < 0 || (x + y == 0 && x > 0)) return -distance<true>(-x, -y);
    const int r = std::max(x, y);
    return 2 * r * (r - 1) + (x == r ? r + y : 3 * r - x);
}


struct Record {
    int radius = 0;
    std::vector<int> centers;

    // The seven-column mask has already established three clear rings.
    // Grow one complete ring at a time without crossing the dividing line.
    template<bool spiral>
    void visit(const Columns& cols, int x, int y, int n) {
        int r = 3;
        while (r < limit && std::max(std::abs(x), std::abs(y)) + r < mid
                && distance<spiral>(x - r - 1, y - r - 1) > 0) {
            const int d = r + 1;
            const Bits full = ((Bits{1} << (2 * d + 1)) - 1) << (limit - d);
            if ((cols[x + mid - d] | cols[x + mid + d]) & full) break;
            const Bits ends = (Bits{1} << (limit - d)) | (Bits{1} << (limit + d));
            bool clear = true;
            for (int i = x + mid - r; i <= x + mid + r; ++i) {
                if (cols[i] & ends) {
                    clear = false;
                    break;
                }
            }
            if (!clear) break;
            ++r;
        }
        if (r == limit) throw std::runtime_error("Increase the outer ring limit");
        if (r > radius) {
            centers.clear();
            radius = r;
        }
        if (r == radius) centers.push_back(n);
    }
};

template<class Sequence>
void array(const Sequence& values, int wrap = 0) {
    std::cout << '[';
    int i = 0;
    for (int n : values) {
        if (i) std::cout << ',';
        if (wrap && i % wrap == 0) std::cout << "\n    ";
        std::cout << n;
        ++i;
    }
    std::cout << ']';
}

void record(const char* name, const Record& data) {
    std::cout << ",\n  " << name << ": {radius: " << data.radius << ", centers: ";
    array(data.centers);
    std::cout << '}';
}

template<bool spiral>
void scan() {
    Columns cols{};
    std::array<int, tiles * tiles> counts{};
    std::map<int, std::map<Bits, std::vector<int>>> patterns;
    Record empty, isolated;
    int complete = 0;
    for (int y = -mid - limit; y <= mid - 3; ++y) {
        const int row = y + limit;
        for (int x = -mid; x <= mid; ++x) {
            auto& col = cols[x + mid];
            col >>= 1;
            if (row > mid) continue;
            const int n = distance<spiral>(x, row) + 1;
            if (n < 2 || (n != 2 && (!(n & 1) || composite[n / 2]))) continue;
            col |= Bits{1} << (2 * limit);
            const int tile = (row + mid) / block * tiles + (x + mid) / block;
            ++counts[tile];
            ++counts[tiles * tiles - 1 - tile];
        }
        if (y < -mid + 3 || (!spiral && y < 3)) continue;
        // The nearest corner must stay strictly on the positive arm.
        // For the spiral this means x+y >= 6, with ties decided by x.
        const int start = std::max(-mid + 3, spiral ? 6 - y : -mid + 3);
        Bits bits = 0;
        for (int x = start - 6; x <= mid - 3; ++x) {
            const Bits column = (cols[x + mid + 3] >> (limit - 3)) & 127;
            bits = ((bits << 7) | column) & ((Bits{1} << 49) - 1);
            if (x < start || distance<spiral>(x - 3, y - 3) <= 0) continue;
            ++complete;
            if (bits == 0 || bits == (Bits{1} << 24)) {
                Record& record = bits ? isolated : empty;
                record.visit<spiral>(cols, x, y, 1 + distance<spiral>(x, y));
            } else {
                const int count = __builtin_popcountll(bits);
                if (count >= 10) patterns[count][bits].push_back(1 + distance<spiral>(x, y));
            }
        }
    }
    std::cout << (spiral ? "spiral" : "rows") << ": {\n  complete: " << complete << ",\n  counts: ";
    array(counts, tiles);
    std::cout << ",\n  dense: {";
    for (const auto& [count, groups] : patterns) {
        std::cout << "\n    " << count << ": [";
        int i = 0;
        for (const auto& [mask, centers] : groups) {
            if (i) std::cout << ',';
            if (i % 10 == 0) std::cout << "\n      ";
            array(centers);
            ++i;
        }
        std::cout << "\n    ],";
    }
    std::cout << "\n  }";
    record("empty", empty);
    record("isolated", isolated);
    std::cout << "\n}";
}

int main() {
    sieve();
    std::cout << "// Generated by tests/scan_map.cpp. Each group lists centers on the positive arm.\n"
              << "const patternMaps = {\n";
    scan<false>();
    std::cout << ",\n";
    scan<true>();
    std::cout << "\n};\n";
}
