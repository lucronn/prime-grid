// Enumerate injections from every subset of the original into all 512 tables.
#include <array>
#include <bitset>
#include <cassert>
#include <iostream>

constexpr int names = 13;
constexpr int all = (1 << names) - 1;
using Codes = std::bitset<512>;
using Matrix = std::array<std::array<int, names>, names>;

struct Results {
    long placements = 0;
    long completions = 0;
    int original_slots = 0;
    long other_shapes = 0;
    int example = -1;
    std::array<int, names> positions{};
};

std::array<Results, 1 << names> results;
Codes allowed[names][names][4];
Matrix original;
std::array<int, names> image{};

int take_first(int& mask) {
    const int i = __builtin_ctz(mask);
    mask &= mask - 1;
    return i;
}

void extend(int selected, int later, int empty, const Codes& viable, bool translated) {
    const int first = __builtin_ctz(selected);
    const int offset = image[first] - first;
    while (later) {
        const int i = take_first(later);
        const int mask = selected | (1 << i);
        int slots = empty;
        // Exactly one direction has the first two surviving names in order.
        if (selected == (1 << first)) slots &= all << image[first];
        while (slots) {
            const int j = take_first(slots);
            Codes next = viable;
            int earlier = selected;
            while (earlier) {
                const int h = take_first(earlier);
                next &= allowed[image[h]][j][original[h][i]];
                if (next.none()) break;
            }
            if (next.none()) continue;
            image[i] = j;
            const bool shifted = translated && (j - i == offset);
            Results& r = results[mask];
            ++r.placements;
            r.completions += next.count();
            if (shifted && offset == 0) r.original_slots = next.count();
            if (!shifted) ++r.other_shapes;
            if (!shifted && r.other_shapes == 1) {
                r.positions = image;
                int code = 0;
                while (!next[code]) ++code;
                r.example = code;
            }
            extend(mask, later, empty ^ (1 << j), next, shifted);
        }
    }
}

int main() {
    for (int code = 0; code < 512; ++code) {
        Matrix table{};
        for (auto& row : table)
            for (auto& pair : row) {
                if (!(std::cin >> pair) || pair < 0 || pair > 3) return 1;
            }
        for (int i = 0; i < names; ++i)
            for (int j = 0; j < names; ++j)
                allowed[i][j][table[i][j]].set(code);
        if (code == 19) original = table;
    }
    for (int i = 0; i < names; ++i)
        for (int j = 0; j < names; ++j) {
            image[i] = j;
            extend(1 << i, all & (all << (i+1)), all ^ (1 << j), Codes().set(), true);
        }
    for (int mask = 1; mask <= all; ++mask) {
        if (__builtin_popcount(mask) < 2) continue;
        const Results& r = results[mask];
        assert(r.placements > 0 && r.original_slots > 0);
        std::cout << mask << ' ' << r.placements << ' ' << r.completions << ' '
                  << r.original_slots << ' ' << r.other_shapes << ' ' << r.example;
        if (r.example >= 0)
            for (int i = 0; i < names; ++i)
                if (mask & (1 << i)) std::cout << ' ' << r.positions[i];
        std::cout << '\n';
    }
}
