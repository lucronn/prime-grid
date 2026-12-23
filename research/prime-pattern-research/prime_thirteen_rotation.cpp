// Count opposite prime pairs by reading the two ends directly from an odd sieve.
// Run from the directory containing prime_thirteen.csv with assertions enabled.
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#ifdef NDEBUG
#error Enable arithmetic checks
#endif

constexpr int limit = 536838145;
constexpr int step = 30030;
constexpr int radius = 6;
constexpr int margin = radius * step + radius;

class OddPrimes {
    // Bit i represents 2i+1. Every prime center is odd. In an opposite
    // pair the two endpoints have the same parity and cannot both equal 2.
    std::vector<std::uint64_t> composite;
    void strike(int n) {
        composite[n >> 7] |= std::uint64_t(1) << ((n >> 1) & 63);
    }
public:
    OddPrimes() : composite(1 + (limit >> 7)) {
        strike(1);
        for (int p = 3; p*p <= limit; p += 2) {
            if (!test(p)) continue;
            for (int n = p*p; n <= limit; n += 2*p) strike(n);
        }
    }

    bool test(int odd) const {
        return ((composite[odd >> 7] >> ((odd >> 1) & 63)) & 1) == 0;
    }
};

struct Counts {
    // At most six vertical pairs and 3 + 6*6 other odd pairs.
    std::array<std::array<int, 40>, 7> histogram{};
    int centers = 0;
    int best = -1;
    int ties = 0;
    int small = 0;

    void add(const OddPrimes& primes, int c, int d, const char* group) {
        auto pair = [&](int gap) {
            return primes.test(c-gap) && primes.test(c+gap);
        };
        int vertical = 0, other = 0;
        for (int i = 1; i <= radius; ++i) vertical += pair(i*d);
        // Put the positive horizontal offset on the right. This chooses
        // one endpoint of each nonvertical pair regardless of row order.
        for (int x : {2, 4, 6})
            for (int i = -radius; i <= radius; ++i) other += pair(i*d+x);
        if (c - radius*d - radius <= 13) {
            for (int x = -radius; x <= radius; x += 2) {
                int gap = radius*d+x;
                if (c-gap <= 13 && pair(gap)) {
                    ++small;
                    std::cout << "small " << c-gap << ' ' << c << ' ' << c+gap << '\n';
                }
            }
        }
        ++centers;
        ++histogram[vertical][other];
        int total = vertical + other;
        if (total > best) {
            best = total;
            ties = 0;
        }
        if (total == best) ++ties;
        if (total >= 9 || other >= 8) {
            std::cout << group << " hit " << c << ' ' << d << ' ' << vertical
                      << ' ' << other << '\n';
        }
    }

    void show(const char* group) const {
        std::cout << group << " centers " << centers << " best " << best
                  << " ties " << ties << " small " << small << '\n';
        for (int v = 0; v <= radius; ++v) {
            for (int o = 0; o < 40; ++o) {
                if (histogram[v][o])
                    std::cout << group << " bin " << v << ' ' << o << ' '
                              << histogram[v][o] << '\n';
            }
        }
    }
};

int main() {
    std::ifstream source("prime_thirteen.csv");
    std::string header;
    std::getline(source, header);
    assert(header == "length,first,step,last" || header == "length,first,step,last\r");
    const OddPrimes primes;
    Counts lines, grid;
    int length, first, d, last;
    char a, b, e;
    while (source >> length >> a >> first >> b >> d >> e >> last) {
        assert(a == ',' && b == ',' && e == ',');
        assert(first > radius && first % 2 == 1 && last <= limit-radius);
        assert(length >= 13 && d > 0 && d % step == 0 && last == first + (length-1)*d);
        for (int n = first; n <= last; n += d) assert(primes.test(n));
        for (int c = first+radius*d; c <= last-radius*d; c += d)
            lines.add(primes, c, d, "lines");
    }
    assert(source.eof() && lines.centers == 596);
    lines.show("lines");
    for (int c = 1+margin; c <= limit-margin; c += 2)
        if (primes.test(c)) grid.add(primes, c, step, "grid");
    grid.show("grid");
}
