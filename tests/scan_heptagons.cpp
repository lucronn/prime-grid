// Reproduce the default heptagon grid scan with one CPU thread.
// c++ -O3 -std=c++17 tests/scan_heptagons.cpp -o /tmp/scan-heptagons
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>

constexpr int width = 32767;
constexpr int half = width / 2;
constexpr int last = 1 + (width * width - 1) / 2;
constexpr int limit = 24;
using Bits = std::uint64_t;
constexpr Bits center = Bits{1} << limit;
using Columns = std::array<Bits, width>;

std::vector<bool> composite(last / 2 + 1);

void sieve() {
    composite[0] = true;
    for (int p = 3; p * p <= last; p += 2) {
        if (composite[p / 2]) continue;
        for (int n = p * p; n <= last; n += 2 * p) composite[n / 2] = true;
    }
}

bool prime(int n) {
    return n == 2 || (n > 1 && (n & 1) && !composite[n / 2]);
}

// Each row index increases down the screen. The two halves share the
// partial row through 1. Never let a patch cross it, wrap, or include 1.
bool fits(int x, int y, int n, bool lower, int radius) {
    if (x < radius || x >= width - radius || y < radius || y > half - radius) return false;
    // At the end closest to 1, the last row includes one or three cells.
    const int extra = (x & 1) != lower;
    return n - radius * width - extra >= 2;
}

// Pack the 37 cells within three nearest-neighbor moves in screen order.
// Going one column sideways shortens the column by one cell. Odd center
// columns put the neighboring columns half a step higher on screen.
Bits patch(const Columns& rows, int x) {
    const int odd = x & 1;
    Bits bits = (rows[x] >> (limit - 3)) & 127;
    for (int d = 1; d <= 3; ++d) {
        const int length = 7 - d;
        const int start = limit - 3 + d / 2 + (d & odd);
        const Bits mask = (1 << length) - 1;
        bits = (bits << length) | ((rows[x - d] >> start) & mask);
        bits = (bits << length) | ((rows[x + d] >> start) & mask);
    }
    return bits;
}

// Test a complete patch, ignoring just its central cell.
bool clear(const Columns& rows, int x, int radius) {
    const int first = limit - radius;
    Bits mask = ((Bits{1} << (2 * radius + 1)) - 1) << first;
    if (rows[x] & (mask ^ center)) return false;
    for (int d = 1; d <= radius; ++d) {
        if ((x + d) & 1) mask &= mask >> 1;
        else mask &= mask - 1;
        if ((rows[x - d] | rows[x + d]) & mask) return false;
    }
    return true;
}

struct Record {
    int radius = 0;
    std::vector<int> centers;
    std::array<int, limit + 1> counts{};

    void visit(const Columns& rows, int x, int y, int n, bool lower) {
        int r = 3;
        while (r < limit && fits(x, y, n, lower, r + 1) && clear(rows, x, r + 1)) ++r;
        ++counts[r];
        if (r > radius) {
            radius = r;
            centers.clear();
        }
        if (r == radius) centers.push_back(n);
    }
};

void scan(bool lower) {
    Columns rows{};
    std::array<int, 38> density{};
    Record empty, isolated;
    const char side = lower ? 'L' : 'U';
    for (int y = -limit; y <= half - 3; ++y) {
        const int row = y + limit;
        const int first = lower ? 1 + row * width - half : last - row * width;
        for (int x = 0; x < width; ++x) {
            const int n = lower ? first + x : first - x;
            rows[x] >>= 1;
            if (row <= half && prime(n)) rows[x] |= Bits{1} << (2 * limit);
        }
        if (y < 3) continue;
        for (int x = 3; x < width - 3; ++x) {
            const int n = lower ? 1 + y * width + x - half : last - y * width - x;
            if (!fits(x, y, n, lower, 3)) continue;
            const Bits bits = patch(rows, x);
            const int count = __builtin_popcountll(bits);
            ++density[count];
            if (count >= 9) {
                std::cout << side << " patch " << count << ' ' << bits << ' ' << n << '\n';
            }
            if (!count) empty.visit(rows, x, y, n, lower);
            if (count == 1 && (rows[x] & center)) isolated.visit(rows, x, y, n, lower);
        }
    }
    std::cout << side << " density";
    for (int count : density) std::cout << ' ' << count;
    std::cout << '\n';
    for (const auto* record : {&empty, &isolated}) {
        const char* name = record == &empty ? "empty" : "isolated";
        std::cout << side << ' ' << name << ' ' << record->radius;
        for (int n : record->centers) std::cout << ' ' << n;
        std::cout << '\n' << side << ' ' << name << "-counts";
        for (int r = 3; r <= record->radius; ++r) std::cout << ' ' << record->counts[r];
        std::cout << '\n';
        if (record->radius == limit) throw std::runtime_error("Increase the search radius");
    }
}

int main() {
    sieve();
    scan(true);
    scan(false);
}
