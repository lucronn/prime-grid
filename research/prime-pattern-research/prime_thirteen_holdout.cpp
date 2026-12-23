// Each bit is one candidate column. Rows are separated by the 23-primorial.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <numeric>
#include <random>
#include <tuple>
#include <vector>

using Word = std::uint64_t;
using Hit = std::tuple<int, int, int>;
constexpr Word width = 223092870;

std::vector<Hit> scan(const std::vector<Word>& rows) {
    std::vector<Hit> hits;
    const int size = int(rows.size());
    for (int m = 1; 12 * m < size; ++m) {
        for (int j = 0; j < size - 12 * m; ++j) {
            const Word* row = rows.data() + j;
            Word bits = row[0] & row[m] & row[2*m] & row[3*m] & row[4*m];
            if (!bits) continue;
            bits &= row[5*m] & row[6*m] & row[7*m] & row[8*m];
            if (!bits) continue;
            bits &= row[9*m] & row[10*m] & row[11*m] & row[12*m];
            while (bits) {
                hits.emplace_back(m, j, __builtin_ctzll(bits));
                bits &= bits - 1;
            }
        }
    }
    return hits;
}

double elapsed(std::clock_t start) {
    return double(std::clock() - start) / CLOCKS_PER_SEC;
}

void pilot() {
    std::vector<Word> rows(80000);
    std::mt19937_64 rng(13001);
    for (auto& row : rows)
        row = rng() & rng() & (rng() | rng());
    auto start = std::clock();
    auto hits = scan(rows);
    std::printf("Synthetic hits %zu CPU seconds %.6f\n", hits.size(), elapsed(start));

    rows.resize(1021);
    for (int i = 0; i < 13; ++i) {
        rows[85*i] |= Word(1) << 63;
        rows[1008+i] |= 1;
    }
    std::vector<Hit> check;
    for (int m = 1; m <= 85; ++m)
        for (int end = 12*m; end < int(rows.size()); ++end)
            for (int c = 0; c < 64; ++c) {
                int i = 0;
                while (i < 13 && (rows[end - i*m] & (Word(1) << c))) ++i;
                if (i == 13) check.emplace_back(m, end - 12*m, c);
            }
    assert(check.size() >= 2 && check == scan(rows));
    std::printf("Direct traversal matched %zu hits\n", check.size());
}

// The inverse is used only for positioning a sieve progression modulo p.
Word inverse(Word a, Word p) {
    long left = long(p), right = long(a % p);
    long u = 0, v = 1;
    while (right) {
        long q = left / right;
        std::tie(left, right) = std::make_tuple(right, left - q * right);
        std::tie(u, v) = std::make_tuple(v, u - q * v);
    }
    assert(left == 1);
    return Word(u < 0 ? u + long(p) : u);
}

std::vector<Word> sieve(int size, Word base, const Word* columns) {
    auto limit = int(std::sqrt(double(base + size*width))) + 1;
    assert(Word(limit)*limit > base + size*width && Word(limit) < base);
    std::vector<std::uint8_t> prime(limit+1, 1);
    std::vector<Word> rows(size, ~Word(0));
    for (int p = 2; p <= limit; ++p) {
        if (!prime[p]) continue;
        if (p <= limit / p)
            for (int j = p*p; j <= limit; j += p) prime[j] = 0;
        if (p <= 23) continue;
        const Word inv = inverse(width, p);
        assert(inv * width % p == 1);
        for (int c = 0; c < 64; ++c) {
            const Word offset = (base + columns[c]) % p;
            const int first = int((p-offset) * inv % p);
            const Word keep = ~(Word(1) << c);
            for (int j = first; j < size; j += p) rows[j] &= keep;
        }
    }
    return rows;
}

int main(int argc, char** argv) {
    if (argc == 1) {
        pilot();
        return 0;
    }
    assert(argc == 67);
    const int size = std::atoi(argv[1]);
    const Word base = std::strtoull(argv[2], nullptr, 10);
    assert(size >= 13 && size <= 300000 && base % width == 0);
    Word columns[64];
    for (int c = 0; c < 64; ++c) {
        columns[c] = std::strtoull(argv[c+3], nullptr, 10);
        assert(columns[c] >= 7 && columns[c] <= width-7);
        assert(std::gcd(columns[c], width) == 1);
        if (c) assert(columns[c] > columns[c-1] + 12);
    }
    auto start = std::clock();
    auto rows = sieve(size, base, columns);
    std::fprintf(stderr, "Sieve CPU seconds %.6f\n", elapsed(start));
    start = std::clock();
    auto hits = scan(rows);
    std::fprintf(stderr, "Scan CPU seconds %.6f\n", elapsed(start));
    for (const auto& [m, j, c] : hits)
        std::printf("%d %d %d\n", m, j, c);
}
