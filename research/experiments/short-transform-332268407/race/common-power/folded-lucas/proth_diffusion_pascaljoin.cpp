// Intersect the two small circles forced by the aligned residue certificates.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>

using i64 = std::int64_t;
constexpr int k = 166096403;
constexpr int labels = 1 << 26;
constexpr int block = 1 << 18;

int floor_root(i64 n) {
    assert(n >= 0);
    int x = static_cast<int>(std::sqrt(static_cast<double>(n)));
    while (i64(x) * x > n) --x;
    while (i64(x + 1) * (x + 1) <= n) ++x;
    return x;
}

int lower_root(i64 n) {
    return n <= 1 ? 1 : floor_root(n - 1) + 1;
}

struct Test {
    int prime;
    int base;
    std::array<bool, 313> square{};
};

std::vector<Test> make_tests() {
    std::vector<Test> tests;
    for (int q = 5; q <= 313; q += 2) {
        bool prime = true;
        for (int d = 3; d * d <= q; d += 2) {
            if (q % d == 0) prime = false;
        }
        if (!prime) continue;
        int power = 2, base = 1;
        for (int e = k; e; e >>= 1) {
            if (e & 1) base = base * power % q;
            power = power * power % q;
        }
        Test test{q, base};
        for (int i = 0; i < q; ++i) test.square[i * i % q] = true;
        tests.push_back(test);
    }
    return tests;
}

struct Entry {
    int coordinate;
    int next;
};

struct Counts {
    i64 first = 0;
    i64 second = 0;
    i64 matches = 0;
    i64 emitted = 0;
};

bool passes(const std::vector<Test> &tests, int h, int a, int c) {
    for (const Test &test : tests) {
        const int q = test.prime;
        int point = (a * test.base + c) % q;
        int norm = 1 + (2 * h % q) * test.base * test.base;
        if (!test.square[((norm - point * point) % q + q) % q]) return false;
    }
    return true;
}

// A = a + 2c, B = 8a + c. The other coordinate must be a square
// after subtraction at the original exponent. Retain both signs of A.
void intersect(int h, int A, int B, const std::vector<Test> &tests, Counts &counts) {
    if ((2 * B - A) % 15 != 0) return;
    int a = (2 * B - A) / 15;
    if (a * a > 2 * h) return;
    int c = B - 8 * a;
    assert(A == a + 2 * c);
    ++counts.matches;
    if (!passes(tests, h, a, c)) return;
    ++counts.emitted;
    std::cout << h << ' ' << a << ' ' << c << '\n';
}

// For 1 + 128h = x^2 + 16w^2, orient x to be one modulo eight.
// Each w modulo eight has exactly one permitted x modulo 64.
std::array<int, 8> lifts() {
    std::array<int, 8> result{};
    for (int w = 0; w < 8; ++w) {
        for (int x = 1; x < 64; x += 8) {
            if ((x*x + 16*w*w) % 128 == 1) {
                assert(!result[w]);
                result[w] = x;
            }
        }
        assert(result[w]);
    }
    return result;
}

void scan(int size, bool control) {
    const auto tests = control ? std::vector<Test>() : make_tests();
    const auto residues = lifts();
    std::vector<int> head(block);
    std::vector<Entry> entries;
    Counts counts;
    for (int start = 0; start < size; start += block) {
        int last = std::min(start + block, size) - 1;
        std::fill(head.begin(), head.end(), -1);
        entries.clear();
        // First radius squared is 8+6t. Both coordinates are nonzero mod 3.
        const int low = 8 + 6 * start, high = 8 + 6 * last;
        for (int A = 1; A * A < high; ++A) {
            if (A % 3 == 0) continue;
            int first = lower_root(low - A*A);
            int end = floor_root(high - A*A);
            for (int y = first + ((A ^ first) & 1); y <= end; y += 2) {
                if (y % 3 == 0) continue;
                int index = (A*A + y*y - low) / 6;
                entries.push_back({A, head[index]});
                head[index] = static_cast<int>(entries.size()) - 1;
            }
        }
        counts.first += entries.size();
        const i64 lower = 257 + 384LL * start, upper = 257 + 384LL * last;
        for (int w = 1; 16LL*w*w < upper; ++w) {
            if (w % 3 == 0) continue;
            i64 yy = 16LL*w*w;
            int first = lower_root(lower - yy);
            int end = floor_root(upper - yy);
            for (int sign : {-1, 1}) {
                int residue = sign * residues[w % 8];
                int begin = first + ((residue - first % 64 + 128) % 64);
                for (int u = begin; u <= end; u += 64) {
                    if (u % 3 == 0) continue;
                    i64 norm = i64(u)*u + yy;
                    int index = static_cast<int>((norm - lower) / 384);
                    int h = 2 + 3 * (start + index);
                    ++counts.second;
                    for (int i = head[index]; i >= 0; i = entries[i].next) {
                        int A = entries[i].coordinate;
                        for (int B : {sign * u, 4 * w}) {
                            intersect(h, A, B, tests, counts);
                            intersect(h, -A, B, tests, counts);
                        }
                    }
                }
            }
        }
    }
    std::cerr << counts.first << ' ' << counts.second << ' ' << counts.matches
              << ' ' << counts.emitted << '\n';
}

int main(int argc, char **argv) {
    std::ios::sync_with_stdio(false);
    if (argc == 1) scan(labels, false);
    else if (argc == 2 && std::string(argv[1]) == "--control") scan(256, true);
    else return 2;
}
