// Search every ordered placement of three or four named primes in a table.
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>

using Table = std::array<std::array<int, 13>, 13>;
using Mask = std::uint64_t;

template<int size>
void inspect(const Table& table, int code, const std::array<int, size>& selected) {
    // An unselected name has a bit string of answers with the selected names.
    // In the three-name test we keep both directions. In the four-name test
    // we keep only the answers whose row is selected.
    int used = 0;
    for (int i : selected) used |= 1 << i;
    Mask outside = 0;
    for (int j = 0; j < 13; ++j) {
        if (used & (1 << j)) continue;
        int label = 0;
        for (int i : selected) {
            label = 2*label + table[i][j];
            if constexpr (size == 3) label = 2*label + table[j][i];
        }
        const Mask bit = Mask(1) << label;
        if (outside & bit) return; // Swapping these two names is undetectable.
        outside |= bit;
    }
    int inside = 0, slot = 0;
    for (int i : selected)
        for (int j : selected)
            if (i != j) inside |= table[i][j] << slot++;
    std::cout << code << ' ' << outside << ' ' << inside;
    for (int i : selected) std::cout << ' ' << i;
    std::cout << '\n';
}

int main() {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    for (int code = 0; code < 512; ++code) {
        Table table;
        for (auto& row : table)
            for (int& cell : row) std::cin >> cell;
        assert(std::cin);
        for (int a = 0; a < 13; ++a) {
            for (int b = 0; b < 13; ++b) {
                if (a == b) continue;
                for (int c = 0; c < 13; ++c) {
                    if (a == c || b == c) continue;
                    inspect<3>(table, code, {a,b,c});
                    for (int d = 0; d < 13; ++d)
                        if (d != a && d != b && d != c) inspect<4>(table, code, {a,b,c,d});
                }
            }
        }
    }
}
