// Direct residue matching after removing forced factors from both exponent axes.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <ctime>
#include <fstream>
#include <iostream>
#include <numeric>
#include <string>
#include <sys/resource.h>
#include <vector>

using Word = uint32_t;
using Wide = uint64_t;
using Mask = std::vector<unsigned char>;
constexpr Word Side = 8192, A = 166096406, B = 104795165;
constexpr Word OldLimit = 32397061, Trial = 131072;
constexpr Word Buckets = 32768;
constexpr uint16_t End = 65535;

double seconds() {
    return double(std::clock()) / CLOCKS_PER_SEC;
}

Word power(Wide x, Word e, Word p) {
    Wide y = 1;
    while (e) {
        if (e & 1) y = y * x % p;
        x = x * x % p;
        e >>= 1;
    }
    return Word(y);
}

struct Rule {
    Word p, mx, my, common;
};

struct Catalog {
    std::vector<Rule> prior, fresh;
    Word checked = 0;

    static bool previously_covered(Word p, Word two, Word three) {
        if (p <= Trial || p == 786433 || p == 102036673) return true;
        Word order = std::lcm(two, three);
        if (order / std::gcd(order, 4u) <= 2 * (Side - 1)) return true;
        // The original projective cover used lcm(1,...,j) for j=2,4,...,10.
        constexpr Word scales[] = {2, 12, 60, 840, 2520};
        for (Word j = 0; j < 5; ++j) {
            if (order / std::gcd(order, scales[j]) <= (2048u >> j)) return true;
        }
        return false;
    }

    void consider(Word p, Word limit, const std::vector<uint16_t>& factor) {
        ++checked;
        if (p % 4 == 1 && power(p - 12, (p - 1) / 4, p) != 1) return;
        // With exactly one exponent a multiple of three, at least one base
        // must be a cube modulo p.
        Word two = p - 1, three = p - 1;
        auto strip = [&](Word q) {
            while (two % q == 0 && power(2, two / q, p) == 1) two /= q;
            while (three % q == 0 && power(3, three / q, p) == 1) three /= q;
        };
        strip(3);
        if (two == p - 1 && three == p - 1) return;
        strip(2);
        Word rest = (p - 1) / 6;
        while (rest % 2 == 0) rest /= 2;
        while (rest % 3 == 0) rest /= 3;
        while (rest > 1) {
            assert(rest < factor.size());
            Word q = factor[rest] ? factor[rest] : rest;
            strip(q);
            do {
                rest /= q;
            } while (rest % q == 0);
        }
        Word d = two / std::gcd(two, 2u);
        Word e = (three & 1) ? 2 * three : (three % 4 == 2 ? three / 2 : three);
        Word g = std::gcd(d, e);
        Word mx = d / g, my = e / g;
        if (!(mx & 1) || !(my & 1)) return;
        if (g % 3 == 0 && mx % 3 != 0 && my % 3 != 0) return;
        Rule rule{p, mx, my, g};
        if (previously_covered(p, two, three)) prior.push_back(rule);
        else if (p <= limit) fresh.push_back(rule);
    }

    explicit Catalog(Word limit) {
        Word upper = std::max(limit, OldLimit);
        std::vector<bool> composite(upper + 1);
        std::vector<uint16_t> factor(upper / 6 + 1);
        for (Word i = 2; i * i <= upper; ++i) {
            if (composite[i]) continue;
            for (Word j = i * i; j <= upper; j += i) composite[j] = true;
            for (Word j = i * i; j <= upper / 6; j += i) factor[j] = i;
        }
        // The input mask already applies the factors seven and thirteen.
        for (Word p = 19; p <= upper; p += 6) {
            if (!composite[p]) consider(p, limit, factor);
        }
        consider(102036673, limit, factor);
    }
};

// Use a fixed ratio throughout the progression. The reciprocal estimate
// undercounts the quotient by at most one since each input is below 2^32.
struct Ratio {
    Word ratio, scale, p;
    Ratio(Word r, Word p) : ratio(r), scale((Wide(r) << 32) / p), p(p) {}
    Word operator()(Word x) const {
        Word q = (Wide(x) * scale) >> 32;
        Word value = x * ratio - q * p;
        return value >= p ? value - p : value;
    }
};

Word first(Word start, Word stride, Word multiple) {
    Word delta = (multiple - start % multiple) % multiple;
    while (delta % stride) delta += multiple;
    return delta / stride;
}

bool live(const Mask& rows, Word i, Word j) {
    return rows[(j * Side + i) >> 3] & (1u << (i & 7));
}

struct Match {
    bool inverse = false;
    std::array<uint16_t, Buckets> head;
    std::array<uint16_t, Side> next;
    std::array<Word, Side> key;
    Wide positions = 0, removals = 0, verifications = 0;
    Word used = 0, best = 0, divisor = 0;

    Word apply(const Rule& rule, Mask& rows, bool verify, const Mask* sample = nullptr) {
        auto [p, mx, my, g] = rule;
        Word left = first(A / 2, 2, mx), top = first(B, 4, my);
        if (left >= Side || top >= Side) return 0;
        Word xperiod = mx * (g / std::gcd(g, 2u));
        Word yperiod = my * (g / std::gcd(g, 4u));
        Word right = std::min(Side, left + xperiod);
        Word bottom = std::min(Side, top + yperiod);
        Word base_x = inverse ? (p + 1) / 2 : 2;
        Word base_y = inverse ? p - 3 : (p - 1) / 3;
        Word x = power(base_x, A + 4 * left, p);
        Word y = power(base_y, B + 4 * top, p);
        Ratio advance_x(power(base_x, 4 * mx, p), p);
        Ratio advance_y(power(base_y, 4 * my, p), p);
        head.fill(End);
        positions += (right - left + mx - 1) / mx + (bottom - top + my - 1) / my;
        for (Word i = left; i < right; i += mx) {
            Word slot = x & (Buckets - 1);
            next[i] = head[slot];
            head[slot] = i;
            key[i] = x;
            x = advance_x(x);
        }
        Word hits = 0, individual = 0;
        for (Word j = top; j < bottom; j += my) {
            for (Word i = head[y & (Buckets - 1)]; i != End; i = next[i]) {
                if (key[i] != y) continue;
                for (Word row = j; row < Side; row += yperiod) {
                    for (Word col = i; col < Side; col += xperiod) {
                        if (sample && live(*sample, col, row)) ++individual;
                        if (!live(rows, col, row)) continue;
                        if (verify) {
                            Wide u = power(2, A + 4 * col, p);
                            Wide v = power(3, B + 4 * row, p);
                            assert((u * v + 1) % p == 0);
                            ++verifications;
                        }
                        rows[(row * Side + col) >> 3] &= ~(1u << (col & 7));
                        ++hits;
                    }
                }
            }
            y = advance_y(y);
        }
        if (hits) ++used;
        if (hits > best) {
            best = hits;
            divisor = p;
        }
        removals += hits;
        return individual;
    }
};

void save(const char* name, const Mask& rows) {
    std::ofstream stream(name, std::ios::binary);
    stream.write(reinterpret_cast<const char*>(rows.data()), rows.size());
    assert(stream.good());
}

int main(int argc, char** argv) {
    struct rlimit budget{12, 12};
    assert(setrlimit(RLIMIT_CPU, &budget) == 0);
    assert(argc == 3);
    Word limit = std::stoul(argv[1]);
    assert(limit > Trial && limit <= 16777216);
    bool inverse = std::string(argv[2]) == "inverse";
    Mask rows(Side * Side / 8);
    std::ifstream file("input.bits", std::ios::binary);
    file.read(reinterpret_cast<char*>(rows.data()), rows.size());
    assert(file.good());
    Catalog catalog(limit);
    std::cout << "Prime candidates, prior rules, new rules, CPU s " << catalog.checked
              << ' ' << catalog.prior.size() << ' ' << catalog.fresh.size() << ' '
              << seconds() << std::endl;
    Match old;
    old.inverse = inverse;
    for (const auto& rule : catalog.prior) old.apply(rule, rows, false);
    save("old.bits", rows);
    std::cout << "Prior removals, CPU s " << old.removals << ' ' << seconds() << std::endl;
    Mask source = rows;
    std::ofstream samples("sample.txt");
    Match fresh;
    fresh.inverse = inverse;
    std::array<bool, 8> sampled{};
    std::array<Wide, 4> by_type{};
    for (const auto& rule : catalog.fresh) {
        Word type = (rule.mx > 1) + 2 * (rule.my > 1);
        Word sample_type = type + (rule.p >= limit - 10000 ? 4 : 0);
        bool check = !sampled[sample_type] || rule.p == 142609;
        Wide previous = fresh.removals;
        Word count = fresh.apply(rule, rows, true, check ? &source : nullptr);
        by_type[type] += fresh.removals - previous;
        if (count) {
            samples << rule.p << ' ' << count << '\n';
            sampled[sample_type] = true;
        }
    }
    assert(fresh.removals == fresh.verifications);
    save("new.bits", rows);
    std::cout << "New removals by axis type";
    for (auto count : by_type) std::cout << ' ' << count;
    std::cout << "\nVerified net, active, largest batch, divisor, axis entries, CPU s "
              << fresh.removals << ' ' << fresh.used << ' ' << fresh.best << ' '
              << fresh.divisor << ' ' << fresh.positions << ' ' << seconds() << std::endl;
}
