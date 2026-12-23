// Accumulate an upper bound for each rational shift a/b with 1 <= b < a <= limit.
#include <algorithm>
#include <cstdint>
#include <vector>
#include "grid_affine_word_residues.hpp"

using grid::Residues;
using grid::Word;

extern "C" int score_shifts(const Word* primes, const std::uint32_t* counts,
                            unsigned length, unsigned limit, Word order,
                            std::uint32_t* scores) {
    if (!limit || limit > 4096 || (limit & (limit-1))) return -1;
    std::vector<unsigned> divisor(limit+1), head(2*limit), next(limit+1);
    std::vector<Word> value(limit+1);
    for (unsigned d = 2; d*d <= limit; ++d) {
        if (divisor[d]) continue;
        for (unsigned n = d*d; n <= limit; n += d) divisor[n] = d;
    }
    Word total = 0;
    for (unsigned t = 0; t < length; ++t) {
        const Word q = primes[t];
        total += counts[t];
        if (q <= limit || q >= (Word(1)<<46) || (q-1)%order || total > UINT32_MAX)
            return -2;
        if (!counts[t]) continue;
        const Residues mod(q);
        std::fill(head.begin(), head.end(), 0);
        for (unsigned a = 1; a <= limit; ++a) {
            const unsigned d = divisor[a];
            if (a == 1) value[a] = mod.one;
            else if (d) value[a] = mod.multiply(value[d], value[a/d]);
            else value[a] = mod.power(mod.multiply(a, mod.scale), order);
            auto& slot = head[(value[a]^(value[a]>>17)) & (2*limit-1)];
            for (unsigned b = slot; b; b = next[b]) {
                if (value[b] == value[a])
                    scores[(a-1)*limit + b-1] += counts[t];
            }
            next[a] = slot;
            slot = a;
        }
    }
    return 0;
}
