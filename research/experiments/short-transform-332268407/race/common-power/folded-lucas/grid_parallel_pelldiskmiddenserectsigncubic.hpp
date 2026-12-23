#pragma once
// Independent sieve of X^2-X+1 via X^3=-1 and X != -1.
#include <algorithm>
#include <array>
#include <cstdint>
#include <ctime>
#include <iostream>
#include <stdexcept>
#include <sys/resource.h>
#include <vector>

using Word = uint64_t;
using Wide = unsigned __int128;
constexpr int degree = 279936;  // 6^7
constexpr int step = 6 * degree;
constexpr int lower = 6000, upper = 12000, width = upper - lower;

struct Field {
    Word p, neg_inverse, one, r2;

    explicit Field(Word prime) : p(prime), neg_inverse(1) {
        for (int i = 0; i < 6; ++i) neg_inverse *= 2 - p * neg_inverse;
        neg_inverse = -neg_inverse;
        one = (Wide(1) << 64) % p;
        r2 = Wide(one) * one % p;
    }

    // Montgomery radix 2^64. The corrected sum is below 2^108 for p < 2^43.
    Word mul(Word x, Word y) const {
        Wide t = Wide(x) * y;
        Word correction = Word(t) * neg_inverse;
        Word z = (t + Wide(correction) * p) >> 64;
        return z >= p ? z - p : z;
    }

    Word encode(Word x) const { return mul(x, r2); }
    Word cube(Word x) const { return mul(mul(x, x), x); }
    Word sixth(Word x) const {
        Word c = cube(x);
        return mul(c, c);
    }

    Word power(Word x, Word n) const {
        Word y = one;
        while (n) {
            if (n & 1) y = mul(y, x);
            x = mul(x, x);
            n >>= 1;
        }
        return y;
    }

    bool primitive_sixth(Word x) const {
        Word sum = mul(x, x) + one;
        return sum == x || sum == x + p;
    }

    // When X is primitive of order 6, X^k = a^(D*k) has order 6/gcd(6,k).
    bool active(Word a_to_d, int k) const {
        Word z = power(a_to_d, k);
        switch (k % 6) {
            case 0: return z == one;
            case 3: return z == p - one;
            case 1: case 5: return primitive_sixth(z);
            default: return primitive_sixth(p - z);
        }
    }
};

int first_multiple(int r) {
    // Solve step*k + 1 = 0 (mod r) for a prime r >= 5.
    Word inverse = 1, base = step % r;
    for (int n = r - 2; n; n >>= 1) {
        if (n & 1) inverse = inverse * base % r;
        base = base * base % r;
    }
    return r - inverse;
}

struct Range {
    std::vector<int> rows, bases;
    std::vector<uint8_t> composite;
    std::array<int, upper> divisor{};

    explicit Range(int bits) : composite(((Word(1) << bits) - 1) / step + 1) {
        int bound = std::max(29000, 1 << ((bits + 1) / 2));
        std::vector<int> least(bound + 1);
        for (int r = 2; r <= bound; ++r) {
            if (least[r]) continue;
            for (int n = r; n <= bound; n += r)
                if (!least[n]) least[n] = r;
            if (r < upper) bases.push_back(r);
            if (r >= 18000 && r < 29000) rows.push_back(r);
            // For bits <= 43 the first prime of this form, 5,038,849, exceeds bound.
            if (r >= 5)
                for (size_t k = first_multiple(r); k < composite.size(); k += r)
                    composite[k] = 1;
        }
        std::copy_n(least.begin(), upper, divisor.begin());
        bases.insert(bases.end(), rows.begin(), rows.end());
    }
};

struct Grid {
    const Range& range;
    std::vector<uint8_t> mask;
    std::vector<Word> prefix;
    std::array<Word, 29000> powers;
    std::array<uint16_t, upper> next;
    std::array<uint16_t, 16384> head;
    Word matches = 0, rejected = 0, removed = 0, population = 0;

    explicit Grid(const Range& r)
        : range(r), mask(r.rows.size() * width / 8), prefix(r.rows.size() + 1) {
        for (size_t row = 0; row < r.rows.size(); ++row)
            for (int s = lower; s < upper; ++s) {
                if (s % 257 == 0) continue;
                size_t cell = row * width + s - lower;
                mask[cell / 8] |= 1u << (cell % 8);
                ++population;
            }
    }

    void build_powers(const Field& f) {
        // Compute t^(3*6^8) for the prime bases, then fill in composite columns.
        constexpr size_t lanes = 8;
        for (size_t i = 0; i < range.bases.size(); i += lanes) {
            size_t count = std::min(lanes, range.bases.size() - i);
            Word values[lanes]{};
            for (size_t j = 0; j < count; ++j) values[j] = f.encode(range.bases[i + j]);
            for (int level = 0; level < 8; ++level)
                for (Word& v : values) v = f.sixth(v);
            for (size_t j = 0; j < count; ++j)
                powers[range.bases[i + j]] = f.cube(values[j]);
        }
        for (int n = 4; n < upper; ++n) {
            int d = range.divisor[n];
            if (d != n) powers[n] = f.mul(powers[d], powers[n / d]);
        }
        head.fill(0);
        for (int s = lower; s < upper; ++s) {
            if (s % 257 == 0) continue;
            auto& start = head[powers[s] % head.size()];
            next[s] = start;
            start = s;
        }
    }

    void verify(const Field& f, Word a, size_t row, int s) {
        Word v = f.encode(Word(s) * range.rows[row]);
        Word x = f.power(f.mul(a, f.sixth(v)), degree);
        if (f.cube(x) != f.p - f.one) throw std::logic_error("invalid cubic match");
        ++matches;
        if (x == f.p - f.one) {
            ++rejected;
            return;
        }
        if (!f.primitive_sixth(x)) throw std::logic_error("invalid witness");
        size_t cell = row * width + s - lower;
        uint8_t bit = 1u << (cell % 8);
        auto& byte = mask[cell / 8];
        if (byte & bit) ++removed;
        byte &= ~bit;
    }

    void screen(const Field& f, Word a, Word a_to_d) {
        build_powers(f);
        // X^3 = -1 iff s^(3M) = -1/(a^(3D)*q^(3M)). Batch-invert the q powers.
        prefix[0] = f.one;
        for (size_t i = 0; i < range.rows.size(); ++i)
            prefix[i + 1] = f.mul(prefix[i], powers[range.rows[i]]);
        Word product = f.mul(f.cube(a_to_d), prefix.back());
        Word inverse = f.p - f.power(product, f.p - 2);
        for (size_t row = range.rows.size(); row-- > 0;) {
            Word target = f.mul(inverse, prefix[row]);
            inverse = f.mul(inverse, powers[range.rows[row]]);
            for (int s = head[target % head.size()]; s; s = next[s])
                if (powers[s] == target) verify(f, a, row, s);
        }
    }
};
