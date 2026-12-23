// Independent parity-grid check. Store positive row powers, then query
// negated reciprocal column powers. Ordinary unsigned division throughout.
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace {
using Word = std::uint64_t;
using Wide = unsigned __int128;
constexpr int width = 2675;
constexpr int fields = 58;
constexpr int factors = fields+61;
constexpr int slots = 8192;
constexpr Word exponent = 1 << 21;
using Triple = std::array<int, 3>;
using Powers = std::array<Word, factors>;

void check(bool ok) {
    if (!ok) throw std::runtime_error("Invalid reverse census input or match");
}

Word power(Word base, Word exp, Word q) {
    Word result = 1;
    while (exp) {
        if (exp & 1) result = Wide(result)*base % q;
        exp >>= 1;
        if (exp) base = Wide(base)*base % q;
    }
    return result;
}

// Three residues below 2^42 have a product below 2^126.
Wide value(const Powers& powers, const Triple& triple) {
    return Wide(powers[triple[0]]) * powers[triple[1]] * powers[triple[2]];
}

struct Grid {
    Powers bases;
    std::array<Triple, width> rows, columns;

    Grid() {
        for (auto& v : bases) check(bool(std::cin >> v) && v && v < (Word(1)<<31));
        for (auto* side : {&rows, &columns}) {
            for (auto& triple : *side) {
                for (int& index : triple)
                    check(bool(std::cin >> index) && index >= 0 && index < factors);
                if (side == &columns)
                    for (int index : triple) check(index < fields);
            }
        }
    }

    void census(Word q) const {
        Powers forward, inverse{};
        for (int i = 0; i < factors; ++i) {
            forward[i] = power(bases[i], exponent, q);
            if (i < fields) {
                inverse[i] = power(forward[i], (q-1)/exponent-1, q);
                check(Wide(inverse[i])*forward[i] % q == 1);
            }
        }
        // Store a separate slot for every row, including equal powers.
        std::array<std::uint16_t, slots> index{};
        std::array<Word, width> residues;
        for (int i = 0; i < width; ++i) {
            residues[i] = value(forward, rows[i]) % q;
            int slot = residues[i] % slots;
            while (index[slot]) slot = (slot+1) % slots;
            index[slot] = i+1;
        }
        std::vector<std::uint32_t> hits;
        for (int j = 0; j < width; ++j) {
            const Word target = q-value(inverse, columns[j]) % q;
            for (int slot = target % slots; index[slot]; slot = (slot+1) % slots) {
                const int i = index[slot]-1;
                if (residues[i] != target) continue;
                const Wide row = value(bases, rows[i]) % q;
                const Wide column = value(bases, columns[j]) % q;
                check(power(row*column % q, exponent, q) == q-1);
                hits.push_back(i*width+j);
            }
        }
        const std::uint32_t count = hits.size();
        std::cout.write(reinterpret_cast<const char*>(&count), sizeof(count));
        if (count)
            std::cout.write(reinterpret_cast<const char*>(hits.data()), count*sizeof(hits[0]));
    }
};
} // namespace

int main() {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    const Grid grid;
    Word prior = Word(1)<<41;
    Word q;
    while (std::cin >> q) {
        check(prior < q && q < (Word(1)<<42) && q % (2*exponent) == 1);
        grid.census(q);
        prior = q;
    }
    check(std::cin.eof() && bool(std::cout));
}
