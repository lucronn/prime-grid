// Width eight. Cross out pairs along a column, then look for the two row shapes.
// A final base-two screen only discards composites. Check survivors with FLINT.
#include "prime_thirteen_ranks_sieve.hpp"
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>

namespace {
using Word = std::uint64_t;
constexpr int width = 8;
constexpr int gap = 4*step-width;
constexpr int cut = 211;
constexpr int words = 512;
constexpr Word high = Word(1)<<38;

struct Period {
    int p;
    int inverse = 1;
    std::vector<Word> pairs;

    explicit Period(int prime) : p(prime), pairs(p+words) {
        while ((64LL*step*inverse)%p != 1) ++inverse;
        // Word j covers pairs whose first endpoint is congruent to
        // (64j+i)D modulo p. The sequence repeats after p words.
        for (int j = 0; j < p; ++j) {
            for (int i = 0; i < 64; ++i) {
                int start = (64*j+i)*step;
                if (start%p && (start+gap)%p) pairs[j] |= Word(1)<<i;
            }
        }
        for (int j = p; j < p+words; ++j) pairs[j] = pairs[j-p];
    }
};

bool possible(Word n) {
    if (n <= cut) {
        if (n < 2) return false;
        for (Word p = 2; p*p <= n; ++p)
            if (n%p == 0) return false;
        return true;
    }
    if (n%2 == 0) return false;
    Word base = 2, product = 1;
    for (Word e = n-1; e; e >>= 1) {
        if (e&1) product = __uint128_t(product)*base%n;
        base = __uint128_t(base)*base%n;
    }
    return product == 1;
}

void check(Word n, int mask) {
    for (int j = 0; j < 8; ++j) {
        if (!(mask >> j & 1)) continue;
        if (!possible(n+j*step) || !possible(n+j*step+gap)) return;
    }
    std::cout << n << ' ' << mask << '\n';
}

void examine(Word first, Word bits, int mask) {
    while (bits) {
        Word n = first+step*__builtin_ctzll(bits);
        if (n > high) break;
        check(n,mask);
        bits &= bits-1;
    }
}
} // namespace

int main() {
    std::vector<Period> table;
    for (int p = 17; p <= cut; ++p)
        if (possible(p)) table.emplace_back(p);
    for (int n = 1; n <= cut; ++n)
        for (int m : {231,219}) check(n,m);

    for (int column = 1; column < step; ++column) {
        if (std::gcd(column,step) != 1 || std::gcd(column+gap,step) != 1) continue;
        Word start = column > cut ? column : column+step;
        for (Word first = start; first <= high; first += Word(words)*64*step) {
            std::array<Word,words+1> pairs;
            pairs.fill(~Word(0));
            for (const auto& pattern : table) {
                int index = first*pattern.inverse%pattern.p;
                for (int j = 0; j <= words; ++j)
                    pairs[j] &= pattern.pairs[index+j];
            }
            for (int j = 0; j < words; ++j) {
                // Across the word boundary, both patterns require 0,1,6,7.
                __uint128_t pair = (__uint128_t(pairs[j+1])<<64) | pairs[j];
                Word shared = pair & (pair>>1) & (pair>>6) & (pair>>7);
                if (!shared) continue;
                Word base = first+Word(j)*64*step;
                examine(base, shared & (pair>>2) & (pair>>5), 231);
                examine(base, shared & (pair>>3) & (pair>>4), 219);
            }
        }
    }
}
