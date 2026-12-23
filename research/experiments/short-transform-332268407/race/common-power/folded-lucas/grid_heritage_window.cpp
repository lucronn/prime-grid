// Enumerate the roots of t^(2D) = -W^(-D) in the multiplier interval.
// Use both signs of each product and an exact fixed-point prefilter.
#include "grid_affine_word_residues.hpp"
#include <algorithm>
#include <array>
#include <cassert>
#include <ctime>
#include <iostream>
#include <vector>

using grid::Double;
using grid::Word;
using grid::Residues;

constexpr unsigned degree = 1u << 21;
constexpr unsigned width = 2048;
constexpr unsigned first = 41'974'809;
constexpr unsigned stop = first+(1u << 23);
constexpr Double radix = Double(1) << 64;

struct Sieve {
    std::vector<std::uint16_t> witness;
    Word checked = 0;
    Word hits = 0;

    Sieve() : witness(stop-first) {}

    void scan(unsigned index, const Residues& mod, Word root, Word step) {
        const Word q = mod.p;
        assert(q > 2*stop && q < (Word(1)<<42) && index <= 65535);
        const Word stride = mod.multiply(step,mod.scale);
        const Word jump = mod.power(stride,width);
        assert(mod.power(stride,degree) == q-mod.one);
        const Word window = Word((stop*radix)/q) + q + 1;
        std::array<Word,width> x, fraction;
        for (unsigned i = 0; i < width; ++i) {
            x[i] = root;
            fraction[i] = Word(root*radix/q);
            root = mod.multiply(root,stride);
        }
        Word offset = mod.one;
        for (unsigned j = 0; j < degree/width; ++j) {
            const Word y = mod.multiply(offset,1);
            for (unsigned i = 0; i < width; ++i) {
                // The low word differs from 2^64*(xy mod q)/q by less than q
                // around the circle. Both target intervals are near zero.
                if (fraction[i]*y+window >= 2*window) continue;
                ++checked;
                const Word value = mod.multiply(x[i],offset);
                const Word t = std::min(value,q-value);
                if (t < first || t >= stop) continue;
                ++hits;
                if (!witness[t-first]) witness[t-first] = index;
            }
            offset = mod.multiply(offset,jump);
        }
    }
};

int main() {
    Sieve sieve;
    Word q, root, step;
    unsigned index = 0;
    const auto start = std::clock();
    while (std::cin >> q >> root >> step) sieve.scan(++index,Residues(q),root,step);
    assert(std::cin.eof() && index);
    std::cerr << "Active q, exact products, incidences, CPU s " << index << ' '
              << sieve.checked << ' ' << sieve.hits << ' '
              << double(std::clock()-start)/CLOCKS_PER_SEC << '\n';
    std::cout.write(reinterpret_cast<const char*>(sieve.witness.data()),
                    sieve.witness.size()*sizeof(sieve.witness[0]));
    return std::cout ? 0 : 1;
}
