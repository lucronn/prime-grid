// Signed three-coordinate walks for n = 2*3^e - t^2. The root is at e = 1.
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>

struct Point {
    int t;
    int x;
    int y;
};

using Bits = std::vector<uint8_t>;

void toggle(Bits& bits, int coordinate) {
    auto slot = static_cast<size_t>(std::abs(coordinate) / 2);
    assert((coordinate & 1) && slot / 8 < bits.size());
    bits[slot / 8] ^= 1u << (slot % 8);
}

// The first reading has norm 6*9^m and projects to the first coordinate.
// The second has norm 9^m and a final signed linear projection.
template <bool second>
void walk(Point p, int left, Bits& out) {
    auto [t, x, y] = p;
    if (left == 0) {
        if constexpr (second) {
            toggle(out, -t + x - 2*y);
            toggle(out,  t - x - 2*y);
            toggle(out,  t + x + 2*y);
        } else {
            toggle(out, t);
        }
        return;
    }
    auto descend = [&](int a, int b, int c) {
        int shift = 2*(a+b+c);
        walk<second>({3*a-shift, 3*b-shift, 3*c-shift}, left-1, out);
    };
    descend(-t, x, y);
    descend(t, -x, y);
    descend(t, x, -y);
}

int main(int argc, char** argv) {
    assert(argc == 3);
    int m = std::atoi(argv[1]);
    assert(m >= 1 && m <= 16);
    int radius = std::atoi(argv[2]);
    assert(radius > 0 && radius <= 105442501);
    int64_t square = 6;
    for (int k = 0; k < m; ++k) square *= 9;
    assert(int64_t(radius)*radius < square && square < int64_t(radius+1)*(radius+1));
    Bits first((radius+15)/16), second(first.size());
    walk<false>({1,1,-2}, m, first);
    walk<true>({1,-2,-2}, m-1, second);
    assert(first == second);
    return std::fwrite(first.data(), 1, first.size(), stdout) == first.size() ? 0 : 1;
}
