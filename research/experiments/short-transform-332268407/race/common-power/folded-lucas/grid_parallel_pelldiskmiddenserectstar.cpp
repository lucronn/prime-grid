// Compare translated nine-point screens with a separate lookup per address.
#include <array>
#include <cassert>
#include <cstdint>
#include <ctime>
#include <iostream>
#include <iterator>
#include <string>
#include <sys/resource.h>

using Word = uint32_t;
using Wide = uint64_t;

struct Point {
    int i, j;
};

constexpr int radius = 24;
constexpr Point offsets[] = {
    {0, 0}, {15, 0}, {-15, 0}, {0, 15}, {0, -15},
    {24, 24}, {-24, -24}, {-15, 15}, {15, -15}
};
using Centers = std::array<Point, 14>;

// The same Montgomery reduction as principal_orbit_stream, with R = 2^32.
// For p < 2^29 both the product and the corrected sum fit in 64 bits.
struct Field {
    Word p, negative_inverse, one;

    explicit Field(Word prime) : p(prime), negative_inverse(1), one((Wide{1} << 32) % p) {
        for (int k = 0; k < 5; ++k) negative_inverse *= 2 - p * negative_inverse;
        negative_inverse = -negative_inverse;
    }

    Word mul(Word x, Word y) const {
        Wide xy = Wide(x) * y;
        Word correction = Word(xy) * negative_inverse;
        Word result = (xy + Wide(correction) * p) >> 32;
        return result >= p ? result - p : result;
    }

    Word power(Word x, Word e) const {
        Word value = one;
        while (e) {
            if (e & 1) value = mul(value, x);
            x = mul(x, x);
            e >>= 1;
        }
        return value;
    }

    Word encode(Word x) const {
        return Wide(x) * one % p;
    }
};

// Tabulate three address digits. Include the shared large power in the last.
struct Axis {
    Word low[16], middle[16], high[32];

    Axis(const Field& f, Word base, Word start) {
        Word step = f.power(base, 4);
        low[0] = middle[0] = f.one;
        high[0] = f.power(base, start);
        for (int k = 1; k < 16; ++k) low[k] = f.mul(low[k - 1], step);
        step = f.mul(low[15], step);
        for (int k = 1; k < 16; ++k) middle[k] = f.mul(middle[k - 1], step);
        step = f.mul(middle[15], step);
        for (int k = 1; k < 32; ++k) high[k] = f.mul(high[k - 1], step);
    }

    Word get(const Field& f, int i) const {
        return f.mul(f.mul(low[i & 15], middle[(i >> 4) & 15]), high[i >> 8]);
    }
};

void emit(Point center, Point delta, Word prime) {
    std::cout << center.i + delta.i << ' ' << center.j + delta.j << ' ' << prime << '\n';
}

template<bool shared>
void screen(const Centers& centers, Word a, Word b, Word p) {
    const Field f(p);
    if constexpr (shared) {
        Axis columns(f, f.encode((p + 1) / 2), a - 4 * radius);
        Axis rows(f, f.encode((p - 1) / 3), b - 4 * radius);
        Word targets[std::size(offsets)];
        for (size_t k = 0; k < std::size(offsets); ++k) {
            Point d = offsets[k];
            targets[k] = f.mul(f.power(f.encode(2), 4 * (radius + d.i)),
                               f.power(f.encode(3), 4 * (radius + d.j)));
        }
        for (Point c : centers) {
            Word value = f.mul(columns.get(f, c.i), rows.get(f, c.j));
            for (size_t k = 0; k < std::size(offsets); ++k)
                if (value == targets[k]) emit(c, offsets[k], p);
        }
    } else {
        Axis columns(f, f.encode(2), a);
        Axis rows(f, f.encode(3), b);
        for (Point c : centers) {
            for (Point d : offsets) {
                Word value = f.mul(columns.get(f, c.i + d.i), rows.get(f, c.j + d.j));
                if (value == p - f.one) emit(c, d, p);
            }
        }
    }
}

int main(int argc, char** argv) {
    const rlimit budget{12, 13};
    if (setrlimit(RLIMIT_CPU, &budget) != 0 || argc != 2) return 1;
    std::string mode = argv[1];
    assert(mode == "shared" || mode == "direct");
    Centers centers;
    Word a, b;
    if (!(std::cin >> a >> b)) return 1;
    assert(a > 4 * radius && b > 4 * radius && b % 2);
    for (Point& c : centers) {
        if (!(std::cin >> c.i >> c.j)) return 1;
        for (Point d : offsets)
            assert(0 <= c.i + d.i && c.i + d.i < 8192 &&
                   0 <= c.j + d.j && c.j + d.j < 8192);
    }
    if (std::cin.get() != '\n') return 1;
    std::array<Word, 8192> primes;
    size_t count = 0;
    do {
        std::cin.read(reinterpret_cast<char*>(primes.data()), sizeof(primes));
        assert(std::cin.gcount() % sizeof(Word) == 0);
        size_t size = std::cin.gcount() / sizeof(Word);
        for (size_t k = 0; k < size; ++k) {
            Word p = primes[k];
            assert(p > 3 && p % 6 == 1 && p < (1u << 29));
            if (mode == "shared") screen<true>(centers, a, b, p);
            else screen<false>(centers, a, b, p);
        }
        count += size;
    } while (std::cin);
    assert(std::cin.eof());
    std::cerr << count << ' ' << double(std::clock()) / CLOCKS_PER_SEC << '\n';
}
