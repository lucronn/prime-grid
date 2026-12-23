// Shared trial division for Phi_(12*3^a)(left * right).
#include <algorithm>
#include <cstdint>
#include <vector>
#include "grid_affine_word_residues.hpp"

using grid::Word;
using grid::Double;
using grid::Residues;

extern "C" int check_grid(const Word* left, const Word* right, unsigned size,
                          const Word* trials, const Word* roots, unsigned length,
                          Word m, std::uint16_t* first, unsigned prior,
                          std::uint32_t* counts) {
    if (length > UINT16_MAX || size == 0 || (size & (size-1))) return -1;
    if (prior > length) return -1;
    std::vector<unsigned> head(2*size), next(size);
    std::vector<Word> values(size);
    const auto bucket = [size](Word x) { return (x^(x>>17)) & (2*size-1); };
    for (unsigned trial = 0; trial < length; ++trial) {
        const Word q = trials[trial];
        if (q < 7 || q >= (Word(1)<<46) || (q-1)%(12*m)) return -2;
        const Residues mod(q);
        const auto scale = [&mod,q](Word x) { return mod.multiply(x%q, mod.scale); };
        std::fill(head.begin(), head.end(), 0);
        for (unsigned j = 0; j < size; ++j) {
            values[j] = mod.power(scale(right[j]), 2*m);
            auto& h = head[bucket(values[j])];
            next[j] = h;
            h = j+1;
        }
        const Word a = scale(roots[trial]), b = scale(q+1-roots[trial]);
        for (unsigned i = 0; i < size; ++i) {
            Word inverse = mod.power(scale(left[i]), q-1-2*m);
            for (Word root : {a,b}) {
                Word wanted = mod.multiply(root, inverse);
                for (unsigned slot = head[bucket(wanted)]; slot; slot = next[slot-1]) {
                    if (values[slot-1] != wanted) continue;
                    auto& cell = first[i*size+slot-1];
                    if (!cell) cell = trial+1;
                    // Count every incidence on the frozen population, including repeats.
                    if (cell > prior) ++counts[trial];
                }
            }
        }
    }

    // Independently evaluate the candidate at every recorded divisor.
    for (unsigned i = 0; i < size; ++i) {
        for (unsigned j = 0; j < size; ++j) {
            const unsigned slot = first[i*size+j];
            if (!slot) continue;
            Word q = trials[slot-1];
            Word w = Double(left[i])*right[j] % q;
            w = Double(w)*w % q;
            for (Word d = 1; d < m; d *= 3) {
                Word square = Double(w)*w % q;
                w = Double(square)*w % q;
            }
            if ((Double(w)*w + q + 1 - w) % q) return -3;
        }
    }
    return 0;
}
