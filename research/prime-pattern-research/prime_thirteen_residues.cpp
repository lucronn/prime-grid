// Each request supplies 64 ascending columns and the still needed
// (start row mod 4, row step mod 4) combinations. Return sieve survivors.
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>

using Word = std::uint64_t;
using Columns = std::array<int, 64>;
constexpr int width = 510510;
constexpr int limit = 4093;

struct Sieve {
    int prime;
    int inverse;
};

std::vector<Sieve> make_sieves() {
    std::array<bool, limit + 1> composite{};
    std::vector<Sieve> sieves;
    for (int p = 2; p <= limit; ++p) {
        if (composite[p]) continue;
        for (int n = p*p; n <= limit; n += p) composite[n] = true;
        if (width % p == 0) continue;
        int inverse = 1;
        while ((width % p) * inverse % p != 1) ++inverse;
        sieves.push_back({p, inverse});
    }
    return sieves;
}

template<int terms>
void search(const Columns& starts, int size, int needed, const std::vector<Sieve>& sieves) {
    std::vector<Word> rows(size, ~Word(0));
    for (const auto& [p, inverse] : sieves) {
        for (int k = 0; k < 64; ++k) {
            const int first = (p - starts[k] % p) * inverse % p;
            const Word keep = ~(Word(1) << k);
            for (int r = first; r < size; r += p) rows[r] &= keep;
        }
    }
    for (int slot = 0; slot < 16; ++slot) {
        if (!(needed & (1 << slot))) continue;
        int first_step = slot % 4;
        if (!first_step) first_step = 4;
        for (int m = first_step; (terms-1)*m < size; m += 4) {
            for (int r = slot/4; r < size - (terms-1)*m; r += 4) {
                const Word* row = &rows[r];
                Word possible = row[0] & row[m] & row[2*m] & row[3*m] & row[4*m] & row[5*m];
                if (!possible) continue;
                possible &= row[6*m] & row[7*m] & row[8*m] & row[9*m]
                          & row[10*m] & row[11*m] & row[12*m];
                if constexpr (terms >= 15) possible &= row[13*m] & row[14*m];
                if constexpr (terms == 16) possible &= row[15*m];
                while (possible) {
                    const int k = __builtin_ctzll(possible);
                    std::cout << starts[k] + Word(width)*r << ' ' << Word(width)*m << '\n';
                    possible &= possible-1;
                }
            }
        }
    }
    std::cout << "done" << std::endl;
}

int main() {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    const auto sieves = make_sieves();
    int size, needed, terms;
    while (std::cin >> size >> needed >> terms) {
        assert(terms == 13 || terms == 15 || terms == 16);
        assert(size >= terms && size <= (terms == 15 ? 262144 : 65536));
        assert(needed > 0 && needed < 65536);
        Columns starts;
        for (int& a : starts) {
            std::cin >> a;
            assert(a > limit && a % 8 == 1 && std::gcd(a, width) == 1);
        }
        assert(std::cin);
        if (terms == 13) search<13>(starts, size, needed, sieves);
        else if (terms == 15) search<15>(starts, size, needed, sieves);
        else search<16>(starts, size, needed, sieves);
    }
}
