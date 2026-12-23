// Count 13-by-13 integer patterns and their nonwrapping viewer placements.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <vector>

constexpr int limit = 536838145;
constexpr int side = 13;
constexpr int saved = 14933623 - 6;
using Byte = std::uint8_t;

class Primes {
    // One bit for each odd integer. 2 is handled separately.
    std::vector<std::uint64_t> marked;
    void strike(int n) {
        marked[n >> 7] |= std::uint64_t(1) << ((n >> 1) & 63);
    }
public:
    Primes() : marked(1 + (limit >> 7)) {
        strike(1);
        for (int p = 3; p*p <= limit; p += 2) {
            if (!test(p)) continue;
            for (int n = p*p; n <= limit; n += 2*p) strike(n);
        }
    }
    bool test(int n) const {
        if (n % 2 == 0) return n == 2;
        return ((marked[n >> 7] >> ((n >> 1) & 63)) & 1) == 0;
    }
};

struct Counts {
    std::array<int, 170> hist{};
    int maximum = -1;
    int first = 0;
    void add(int n, int count) {
        ++hist[count];
        if (count > maximum) {
            maximum = count;
            first = n;
        }
    }
    void show(const char *name) const {
        std::cout << name << ' ' << first;
        for (int i = 0; i <= maximum; ++i) std::cout << ' ' << hist[i];
        std::cout << '\n';
    }
};

void census(int width, const Primes &prime) {
    const int span = 12*width+12;
    const int last = limit-span;
    const int mid = width/2;
    Counts arithmetic, point, upper, lower, either, fold, same;
    std::array<Counts, 14> central;
    std::cout << "width " << width << '\n';
    // One running sum per column with 12 extra columns for wrapped rows.
    std::vector<Byte> columns(width+12);
    for (int j = 0; j < width+12; ++j)
        for (int row = 0; row < 12; ++row)
            columns[j] += prime.test(1+j+row*width);
    for (int base = 1; base <= last; base += width) {
        int size = std::min(width, last-base+1);
        for (int j = 0; j < size+12; ++j)
            columns[j] += prime.test(base+j+12*width);
        int sum = 0;
        for (int j = 0; j < 12; ++j) sum += columns[j];
        for (int j = 0; j < size; ++j) {
            sum += columns[j+12];
            int a = base+j;
            int center = a+span/2;
            int length = columns[j+6];
            arithmetic.add(a, sum);
            central[length].add(a, sum);
            if (prime.test(center)) point.add(a, sum);
            if (j == (saved-1)%width) same.add(a, sum);
            // Test the low and high endpoints as possible top left corners.
            int xDown = (mid+j)%width;
            int xUp = (mid+width-j-12)%width;
            bool down = xDown+side <= width;
            bool up = xUp+side <= width;
            if (down) lower.add(a, sum);
            if (up) upper.add(a, sum);
            if (down || up) either.add(a, sum);
            if (sum >= 35 || length == 13)
                std::cout << "high " << a << ' ' << sum << ' ' << length
                          << ' ' << up << ' ' << down << '\n';
            sum -= columns[j];
        }
        for (int j = 0; j < size+12; ++j)
            columns[j] -= prime.test(base+j);
    }
    // Signed top-left distances from 1. Count crossings on the actual display.
    for (int t = 1-span; t < 0; ++t) {
        int x = (mid+t+13*width)%width;
        if (x+side > width) continue;
        int sum = 0;
        for (int r = 0; r < side; ++r)
            for (int j = 0; j < side; ++j)
                sum += prime.test(1+std::abs(t+r*width+j));
        fold.add(t, sum);
        if (sum >= 35) std::cout << "crossing " << t << ' ' << sum << '\n';
    }
    arithmetic.show("arithmetic");
    point.show("point");
    same.show("same");
    upper.show("upper");
    lower.show("lower");
    either.show("either");
    fold.show("fold");
    for (int i = 0; i <= 13; ++i) {
        std::cout << "column" << i;
        central[i].show("");
    }
}

int main() {
    const Primes prime;
    census(30030, prime);
    census(32767, prime);
}
