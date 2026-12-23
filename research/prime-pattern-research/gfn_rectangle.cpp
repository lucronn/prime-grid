// Direct spot screen for the rectangular and clipped GFN lists, through 40 bits.
#include "../eff-prime-search/quartet_pairs.h"

#include <iostream>
#include <vector>

using quartet_pairs::ScaledProduct;
using quartet_pairs::Wide;
using quartet_pairs::Word;
using quartet_pairs::require;

#ifndef GFN_SHIFT
#define GFN_SHIFT 44
#endif
constexpr unsigned shift = GFN_SHIFT;
static_assert(shift == 8 || shift == 44 || shift == 48);
constexpr unsigned steps = shift == 8 ? 23 : 22;
constexpr unsigned progression = 1u << (steps+1);

int main() {
    size_t count;
    require(bool(std::cin >> count) && count == 4096, "sample size");
    std::vector<Word> factors(count);
    for (auto& d : factors) {
        require(bool(std::cin >> d) && d%3, "radix factor");
        if (shift == 8) {
            require(d < (Word(1) << 32), "doubled exponent factor");
        } else {
            require((d & 1) && d < (Word(1) << shift), "odd part");
        }
    }
    std::vector<uint32_t> marks(count);
    Word q, previous = Word(1) << 32;
    int seen = 0;
    while (std::cin >> q) {
        require(q > previous && q < (Word(1) << 40) && (q-1) % progression == 0, "progression");
        const ScaledProduct multiply(q);
        const Word one = (Wide(1) << 64) % q;
        const Word seed = ((Wide(1) << (shift+64)) % q)*one % q;
        for (size_t i = 0; i < count; ++i) {
            if (marks[i]) continue;
            Word value = multiply(factors[i] % q, seed);
            for (unsigned step = 0; step < steps; ++step) value = multiply(value, value);
            if (value == q-one) marks[i] = (q-1) / progression;
        }
        ++seen;
        previous = q;
    }
    require(std::cin.eof() && seen == (shift == 8 ? 4858 : 9704), "incomplete prime list");
    std::cout.write(reinterpret_cast<const char*>(marks.data()), marks.size()*sizeof(uint32_t));
    require(bool(std::cout), "incomplete screen");
}
