// All prime quadratics fitting the 13 saved rows and using no original prime.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>

using Word = std::uint64_t;
constexpr int A = 14933623, D = 30030, R = D/2-1;
using Strip = std::array<Word, (R+64)/64+1>;  // last word is empty padding

bool prime(int n) {
    if (n < 2) return false;
    for (int d = 2; d*d <= n; ++d)
        if (n%d == 0) return false;
    return true;
}

struct Path {
    int h, s, c;
    int offset(int i) const { return h*i*i+s*i+c; }
    int value(int i) const { return A+D*(i+6)+offset(i); }
};

struct Best {
    int radius = R, count = 0;
    std::vector<Path> nearest;
    void add(Path path, int r) {
        ++count;
        if (r > radius) return;
        if (r < radius) nearest.clear();
        radius = r;
        nearest.push_back(path);
    }
    void show(const char *label) const {
        std::cout << label << " count, radius, ties "
                  << count << ' ' << radius << ' ' << nearest.size() << '\n';
        for (const auto &path : nearest) {
            std::cout << "h,s,c " << path.h << ' ' << path.s << ' ' << path.c << '\n';
            for (int i = -6; i <= 6; ++i) std::cout << path.value(i) << ' ';
            std::cout << '\n';
        }
    }
};

Word read64(const Strip &strip, int start) {
    assert(start >= 0 && start <= R);
    int word = start/64, shift = start%64;
    if (shift == 0) return strip[word];
    return (strip[word] >> shift) | (strip[word+1] << (64-shift));
}

int main() {
    std::array<Strip, 13> strips{};
    for (int i = 0; i < 13; ++i) {
        for (int j = 0; j <= R; ++j) {
            int shift = 2*j-R;
            if (shift && prime(A+D*i+shift))
                strips[i][j/64] |= Word(1) << (j%64);
        }
    }
    Best all, right, left;
    int positive = 0;
    std::uint64_t attempts = 0;
    for (int h = -R/18; h <= R/18; ++h) {
        if (!h) continue;
        for (int s = -R/6; s <= R/6; ++s) {
            if ((s-h)%2) continue;
            std::array<int, 13> shifts;
            for (int i = -6; i <= 6; ++i) shifts[i+6] = (h*i*i+s*i)/2;
            auto [low, high] = std::minmax_element(shifts.begin(), shifts.end());
            int first = -*low, last = R-*high;
            if (first > last) continue;
            attempts += last-first+1;
            for (int j = first; j <= last; j += 64) {
                Word good = read64(strips[6], j);
                if (last-j < 63) good &= (Word(1) << (last-j+1))-1;
                // Early exits avoid reading most of the 13 shifted words.
                for (int i : {0, 12, 3, 9, 1, 2, 4, 5, 7, 8, 10, 11}) {
                    good &= read64(strips[i], j+shifts[i]);
                    if (!good) break;
                }
                for (; good; good &= good-1) {
                    int c = 2*(j+__builtin_ctzll(good))-R;
                    Path path{h, s, c};
                    int lo = 2*(*low)+c, hi = 2*(*high)+c;
                    int r = std::max(-lo, hi);
                    assert(r <= R);
                    for (int i = -6; i <= 6; ++i) {
                        assert(path.offset(i) && std::abs(path.offset(i)) <= r);
                        assert(prime(path.value(i)));
                    }
                    all.add(path, r);
                    std::cout << "Curve " << h << ' ' << s << ' ' << c << '\n';
                    if (lo > 0) right.add(path, r);
                    if (hi < 0) left.add(path, r);
                    positive += h > 0;
                }
            }
        }
    }
    std::cout << "Odd-entry sequences before removing anchors " << attempts << '\n';
    std::cout << "Positive curvature " << positive << '\n';
    all.show("Free");
    right.show("Right");
    left.show("Left");
}
