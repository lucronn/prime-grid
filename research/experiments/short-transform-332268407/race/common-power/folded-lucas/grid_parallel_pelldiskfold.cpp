// Evaluate the 12-, 13- and 14-bit joins on the compressed quarter disk over GF(2^33).
#include <array>
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>

using Word = std::uint64_t;
using Triple = std::array<Word, 3>;
constexpr Word period = (Word(1) << 33) - 1;
constexpr Word polynomial = 8589950281;  // Binary Conway polynomial from FLINT.
constexpr Word split = 1 << 17;
constexpr Word quarter = 4096;
constexpr Word buckets = 4 * quarter;
constexpr Word strips = 4096;
constexpr Word length = 1 << 15;
constexpr std::array<Word, 8> x_offsets{1, 31, 41, 49, 71, 79, 89, 119};
constexpr std::array<Word, 4> y_offsets{4, 16, 44, 56};

Word advance(Word a) {
    return (a << 1) ^ ((Word(0) - (a >> 32)) & polynomial);
}

Word multiply(Word a, Word b) {
    Word value = 0;
    for (int i = 0; i < 33; ++i) {
        value ^= (Word(0) - (b & 1)) & a;
        a = advance(a);
        b >>= 1;
    }
    return value;
}

struct Powers {
    std::vector<Word> low = std::vector<Word>(split, 1);
    std::vector<Word> high = std::vector<Word>((period + 1) / split, 1);

    Powers() {
        for (Word i = 1; i < low.size(); ++i) low[i] = advance(low[i - 1]);
        Word step = advance(low.back());
        for (Word i = 1; i < high.size(); ++i) high[i] = multiply(high[i - 1], step);
    }

    Word operator()(Word exponent) const {
        Word e = exponent % period;
        return multiply(low[e % split], high[e / split]);
    }
};

template <std::size_t N, class Visit>
void points(Word begin, Word end, const std::array<Word, N>& offsets, Word stride, Visit visit) {
    for (Word offset : offsets) {
        Word first = begin + (offset + stride - begin % stride) % stride;
        for (Word value = first; value < end; value += stride) visit(value);
    }
}

int main(int argc, char** argv) {
    if (argc == 4) {
        // Count how many of the three decoded words belong to the prime grid.
        Triple wanted{std::stoull(argv[1]), std::stoull(argv[2]), std::stoull(argv[3])};
        Word label = 1;
        int hits = 0;
        for (Word t = 0; t < 71582789; ++t) {
            for (Word w : wanted) hits += (label == w);
            label = advance(label);
        }
        std::cout << hits << '\n';
        return 0;
    }
    if (argc != 1) return 2;
    Powers power;
    std::vector<Triple> first_quarter(buckets), plus(buckets), minus(buckets);
    std::cin.read(reinterpret_cast<char*>(first_quarter.data()), buckets * sizeof(Triple));
    if (!std::cin) return 1;
    Triple lower{}, higher{}, finest{};
    Word x_limit = 0;
    for (Word i = strips; i-- > 0;) {
        // ceil(sqrt(strips^2 - i^2)), using integer comparisons only.
        Word height = x_limit / length;
        while (height * height + i * i < strips * strips) ++height;
        points(x_limit, height * length, x_offsets, 120, [&](Word x) {
            Word a = (x * x - 1) / 240;
            auto& row = ((x % 4 == 1) ? plus : minus)[a % buckets];
            for (int j = 0; j < 3; ++j) row[j] ^= power((2 * j + 1) * a);
        });
        x_limit = height * length;
        Word shift = (height % 4) * quarter;
        // Three quarters give the first quarter shifted by half the buckets.
        Word base = (height % 4 == 1) ? 2 * quarter : 0;
        points(i * length, (i + 1) * length, y_offsets, 60, [&](Word y) {
            Word b = (y * y - 16) / 240;
            // c = (K + Q - 17)/240 = -1/15 modulo 16384.
            constexpr Word c = 4369;
            static_assert((15 * c + 1) % buckets == 0);
            Word index = (c - b) & (buckets - 1);
            std::array<Triple, 4> rows{};
            for (Word part = 0; part < 4; ++part) {
                Word target = (index + part * quarter) % buckets;
                const auto& left = plus[(target - shift) % buckets];
                const auto& right = minus[(target + shift) % buckets];
                for (int j = 0; j < 3; ++j) {
                    rows[part][j] = left[j] ^ right[j];
                    if (height % 2) rows[part][j] ^= first_quarter[target ^ base][j];
                }
            }
            for (int j = 0; j < 3; ++j) {
                Word value = power((2 * j + 1) * b);
                Word even = rows[0][j] ^ rows[2][j];
                finest[j] ^= multiply(value, rows[0][j]);
                higher[j] ^= multiply(value, even);
                lower[j] ^= multiply(value, even ^ rows[1][j] ^ rows[3][j]);
            }
        });
    }
    for (auto result : {lower, higher, finest}) {
        std::cout << result[0] << ' ' << result[1] << ' ' << result[2] << '\n';
    }
}
