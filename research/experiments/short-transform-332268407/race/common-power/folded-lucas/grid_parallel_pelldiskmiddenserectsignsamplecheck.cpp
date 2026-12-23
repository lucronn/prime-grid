// Independent paired-sign scan. The only output on stdout is a two-bit mask.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <ctime>
#include <iostream>
#include <stdexcept>
#include <sys/resource.h>
#include <utility>
#include <vector>

using Word = std::uint64_t;
using Wide = unsigned __int128;
constexpr Word degree = 4782969;  // 3^14
constexpr Word stride = 6 * degree;
constexpr Word limit = Word{1} << 44;
constexpr int root_limit = 1 << 22;

// All residues are ordinary integers below p. For 2^24 < p < 2^44,
// (x*y)>>24 and floor(2^88/p) both fit in a word. The quotient estimate
// is low by less than 2^24/p + x*y/2^88 < 2 before final truncation.
struct Arithmetic {
    Word p, reciprocal;
    explicit Arithmetic(Word prime) : p(prime), reciprocal((Wide{1} << 88) / prime) {}

    Word mul(Word x, Word y) const {
        Wide value = Wide{x} * y;
        Word high = value >> 24;
        Word quotient = (Wide{high} * reciprocal) >> 64;
        Word result = Word(value) - quotient * p;
        if (result >= p) result -= p;
        if (result >= p) result -= p;
        return result;
    }

    Word power(Word base, Word exponent) const {
        Word result = base;
        for (int bit = int(std::bit_width(exponent)) - 2; bit >= 0; --bit) {
            result = mul(result, result);
            if ((exponent >> bit) & 1) result = mul(result, base);
        }
        return result;
    }

    Word cube_root() const {
        for (Word base = 2; base < p; ++base) {
            Word z = power(base, (p - 1) / 3);
            if (z == 1) continue;
            if ((Wide{z} * z + z + 1) % p != 0)
                throw std::logic_error("cube root verification failed");
            return z;
        }
        throw std::logic_error("missing primitive root");
    }
};

// First positive k with stride*k + 1 divisible by prime.
int first_strike(int prime) {
    int64_t a = prime, b = stride % prime;
    int64_t x = 0, y = 1;
    while (b) {
        int64_t q = a / b;
        a -= q * b;
        x -= q * y;
        std::swap(a, b);
        std::swap(x, y);
    }
    return x > 0 ? prime - x : -x;
}

struct Product {
    int left, right;
};

struct Plan {
    std::vector<Word> trials;
    std::vector<int> small, large, columns;
    std::vector<Product> rows, products;
    std::vector<int> least = std::vector<int>(root_limit + 1);
    std::vector<int> slot = std::vector<int>(50000, -1);

    // Split smooth columns by their least prime, sharing the suffixes.
    int include(int s) {
        if (slot[s] >= 0) return slot[s];
        int p = least[s];
        int rest = include(s / p);
        slot[s] = int(small.size() + products.size());
        products.push_back({slot[p], rest});
        return slot[s];
    }

    Plan() {
        std::vector<uint8_t> composite((limit - 1) / stride + 1);
        for (int r = 2; r <= root_limit; ++r) {
            if (least[r]) continue;
            for (int j = r; j <= root_limit; j += r)
                if (!least[j]) least[j] = r;
            if (r >= 5)
                for (size_t k = first_strike(r); k < composite.size(); k += r)
                    composite[k] = 1;
            if (r >= 3 && r < 193) {
                slot[r] = int(small.size());
                small.push_back(r);
            }
            if (r >= 193 && r < 2000) large.push_back(r);
        }
        for (size_t k = 1; k < composite.size(); ++k)
            if (!composite[k]) trials.push_back(stride * k + 1);
        for (int s = 35001; s < 50000; s += 2) {
            int rest = s;
            while (rest > 1 && least[rest] < 193) rest /= least[rest];
            if (rest == 1) columns.push_back(include(s));
        }
        for (int q = 270760; q <= 380000; ++q) {
            int a = least[q], b = q / a;
            if (a >= 193 && a < b && b < 2000 && least[b] == b)
                rows.push_back({a, b});
        }
        if (columns.size() != 1451 || rows.size() != 2819 || trials.size() != 61861)
            throw std::logic_error("incorrect grid or trial size");
    }
};

struct Scan {
    const Plan& plan;
    std::vector<Word> inverse, row_value;
    std::array<Word, 2000> power{};
    std::array<int16_t, 16384> head;
    std::vector<int16_t> next;
    std::vector<uint8_t> mask;
    Word matches = 0, removed = 0;

    explicit Scan(const Plan& grid)
        : plan(grid), inverse(grid.small.size() + grid.products.size()),
          row_value(grid.rows.size()), next(grid.rows.size()),
          mask((grid.rows.size() * grid.columns.size() + 3) / 4, 255) {
        size_t last = grid.rows.size() * grid.columns.size() % 4;
        if (last) mask.back() = (1 << (2 * last)) - 1;
    }

    static Word folded(Word y, Word p) { return std::min(y, p - y); }

    void lookup(Word target, Word p, size_t column) {
        Word opposite = p - target;
        int row = head[folded(target, p) % head.size()];
        for (; row >= 0; row = next[row]) {
            bool positive = row_value[row] == target;
            if (!positive && row_value[row] != opposite) continue;
            ++matches;
            size_t bit = 2 * (row * plan.columns.size() + column) + !positive;
            uint8_t flag = 1u << (bit % 8);
            auto& byte = mask[bit / 8];
            if (byte & flag) {
                byte ^= flag;
                ++removed;
            }
        }
    }

    void run(Word prime) {
        Arithmetic field(prime);
        for (int a : plan.large) power[a] = field.power(a, degree);
        head.fill(-1);
        for (size_t j = 0; j < plan.rows.size(); ++j) {
            auto [a, b] = plan.rows[j];
            Word y = field.mul(power[a], power[b]);
            row_value[j] = y;
            auto& bucket = head[folded(y, prime) % head.size()];
            next[j] = bucket;
            bucket = int16_t(j);
        }
        size_t pos = 0;
        for (int a : plan.small) inverse[pos++] = field.power(a, prime - 1 - degree);
        for (auto [left, right] : plan.products)
            inverse[pos++] = field.mul(inverse[left], inverse[right]);

        // A hit has q^D = +/-rho/(3s)^D or +/-rho^2/(3s)^D.
        Word root = field.cube_root();
        Word first = field.mul(root, inverse[plan.slot[3]]);
        Word second = field.mul(prime - 1 - root, inverse[plan.slot[3]]);
        for (size_t i = 0; i < plan.columns.size(); ++i) {
            Word c = inverse[plan.columns[i]];
            lookup(field.mul(first, c), prime, i);
            lookup(field.mul(second, c), prime, i);
        }
    }
};

int main() {
    rlimit cap{13, 13};
    if (setrlimit(RLIMIT_CPU, &cap)) return 2;
    Plan plan;
    Scan scan(plan);
    for (Word p : plan.trials) scan.run(p);
    std::cerr << "Trials, columns, rows " << plan.trials.size() << ' '
              << plan.columns.size() << ' ' << plan.rows.size()
              << "\nHits, removed, CPU seconds " << scan.matches << ' '
              << scan.removed << ' ' << double(clock()) / CLOCKS_PER_SEC << '\n';
    std::cout.write(reinterpret_cast<const char*>(scan.mask.data()), scan.mask.size());
    return std::cout ? 0 : 3;
}
