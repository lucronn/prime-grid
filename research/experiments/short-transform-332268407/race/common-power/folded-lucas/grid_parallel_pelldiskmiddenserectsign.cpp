// Enumerate trial hits by matching the two primitive sixth roots at once.
#include "grid_affine_word_residues.hpp"
#include <array>
#include <cassert>
#include <ctime>
#include <iostream>
#include <sys/resource.h>
#include <vector>

using grid::Word;
using grid::Double;
using grid::Residues;
constexpr int first = 6000, end = 12000, width = end - first;
constexpr Word degree = 279936, stride = 6 * degree;
constexpr Word coefficient = 61487 * 21523;
constexpr int slots = 8192;

struct Entry {
    Word key;
    int row, next;
};

Word sixth_power(const Residues& mod, Word value) {
    // The full exponent 6D is 6^8.
    for (int i = 0; i < 8; ++i) {
        Word cube = mod.multiply(mod.multiply(value, value), value);
        value = mod.multiply(cube, cube);
    }
    return value;
}

Word plain_power(Word base, Word exponent, Word p) {
    Word result = 1;
    while (exponent) {
        if (exponent & 1) result = Double(result)*base % p;
        exponent >>= 1;
        base = Double(base)*base % p;
    }
    return result;
}

struct Screen {
    std::vector<Word> rows;
    std::vector<uint8_t> mask;
    std::vector<Entry> entries;
    std::vector<Word> prefix;
    std::array<int, slots> head;
    std::array<Word, end> values;
    std::array<int, end> divisor{};
    std::vector<int> small_primes;
    Word hits = 0, removed = 0, tables = 0;

    explicit Screen(int size) : rows(size), mask(size * width / 8, 255), prefix(size+1) {
        for (int row = 0; row < size; ++row) {
            std::cin >> rows[row];
            for (int s = first; s < end; ++s)
                if (s % 257 == 0) clear(row, s);
        }
        removed = 0;
        for (int i = 2; i < end; ++i) {
            if (divisor[i]) continue;
            small_primes.push_back(i);
            for (int j = i*i; j < end; j += i)
                if (!divisor[j]) divisor[j] = i;
        }
        entries.reserve(2*size);
    }

    void clear(int row, int s) {
        int id = row * width + s - first;
        uint8_t bit = 1u << (id % 8);
        if (mask[id / 8] & bit) {
            mask[id / 8] &= ~bit;
            ++removed;
        }
    }

    void add(Word key, int row) {
        int slot = key % slots;
        entries.push_back({key, row, head[slot]});
        head[slot] = int(entries.size()) - 1;
    }

    void scan(Word p, Word root, Word other) {
        Residues mod(p);
        Word a = mod.multiply(coefficient % p, mod.scale);
        Word two = mod.multiply(2, mod.scale);
        a = mod.multiply(a, mod.power(two, 403));
        Word common = mod.power(a, degree);
        // Invert all row factors using one field inverse.
        prefix[0] = common;
        for (size_t j = 0; j < rows.size(); ++j)
            prefix[j+1] = mod.multiply(prefix[j], mod.multiply(rows[j], mod.scale));
        Word reciprocal = mod.power(prefix.back(), p-2);
        for (int j = int(rows.size())-1; j >= 0; --j) {
            prefix[j] = mod.multiply(prefix[j], reciprocal);
            reciprocal = mod.multiply(reciprocal, mod.multiply(rows[j], mod.scale));
        }
        Word common_inverse = reciprocal;
        assert(mod.multiply(common_inverse,common)==mod.one);
        Word target = mod.multiply(common_inverse, mod.multiply(root, mod.scale));
        Word second = mod.multiply(common_inverse, mod.multiply(other, mod.scale));
        head.fill(-1);
        entries.clear();
        for (int j = 0; j < int(rows.size()); ++j) {
            Word key = sixth_power(mod, prefix[j]);
            add(mod.multiply(target, key), j);
            if (other) add(mod.multiply(second, key), j);
        }
        tables += entries.size();
        // Composite column powers need only a product of two earlier entries.
        for (int s : small_primes)
            values[s] = sixth_power(mod, mod.multiply(s, mod.scale));
        Word ordinary = mod.multiply(a, 1);
        for (int s = 2; s < end; ++s) {
            int d = divisor[s];
            if (d) values[s] = mod.multiply(values[d], values[s/d]);
            if (s < first || s % 257 == 0) continue;
            Word key = values[s];
            for (int i = head[key % slots]; i != -1; i = entries[i].next) {
                const Entry& entry = entries[i];
                if (entry.key != key) continue;
                // Independently verify each incidence with ordinary remainders.
                Word v = s * rows[entry.row];
                Word b = Double(ordinary) * plain_power(v, 6, p) % p;
                Word x = plain_power(b, degree, p);
                assert((Double(x)*x + p + 1 - x) % p == 0);
                ++hits;
                if (!removed) std::cerr << "First strike " << s << ' ' << rows[entry.row] << ' ' << p << '\n';
                clear(entry.row, s);
            }
        }
    }
};

int main() {
    rlimit cap{14,15};
    if (setrlimit(RLIMIT_CPU, &cap)) return 1;
    int size;
    if (!(std::cin >> size) || size<1 || size>2000) return 1;
    Screen screen(size);
    Word p, root, other;
    size_t total = 0;
    while (std::cin >> p >> root >> other) {
        assert(p >= 608020993);
        assert(p < (Word{1}<<40) && p % stride == 1);
        screen.scan(p,root,other);
        ++total;
    }
    assert(std::cin.eof() && total);
    std::cerr << "Active primes, table entries, incidences, removed, CPU seconds "
              << total << ' ' << screen.tables << ' ' << screen.hits << ' '
              << screen.removed << ' ' << double(std::clock())/CLOCKS_PER_SEC << '\n';
    std::cout.write(reinterpret_cast<const char*>(screen.mask.data()), screen.mask.size());
    return std::cout ? 0 : 1;
}
