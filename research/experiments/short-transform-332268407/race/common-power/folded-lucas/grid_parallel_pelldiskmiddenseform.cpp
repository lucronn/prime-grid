// Pack the labels of each quadratic residue progression into 64-bit masks.
#include <cassert>
#include <cstdint>
#include <vector>

using Word = std::uint32_t;
using Bits = std::uint64_t;

namespace {
constexpr Word wheel = 7 * 11 * 13 * 17;
constexpr Word max_columns = ((1u << 27) / wheel + 64) / 64;

// For label j = row + wheel*t the square condition modulo p has the form
// 30*(row + shift + wheel*t) square. Precompute all p possible phase shifts.
struct Mask {
    Word p;
    std::vector<Bits> values;

    Mask(Word prime, Word columns) : p(prime), values(p * columns) {
        std::vector<bool> square(p);
        for (Word i = 0; i < p; ++i) square[i * i % p] = true;
        for (Word row = 0; row < p; ++row) {
            for (Word t = 0; t < columns * 64; ++t) {
                if (square[Bits(30) * (row + wheel * t) % p]) {
                    values[row * columns + t / 64] |= Bits(1) << (t % 64);
                }
            }
        }
    }
};
} // namespace

extern "C" void filter_rows(Word width, const Word* primes, Word nprimes,
                            const Word* shifts, Word rows, Word* counts) {
    assert(width && width <= (1u << 27) && nprimes >= 8);
    const Word columns = ((width - 1) / wheel + 64) / 64;
    assert(columns <= max_columns);
    std::vector<Word> allowed;
    std::vector<bool> residues(wheel);
    for (Word t = 0; t < wheel; ++t) residues[t * t % wheel] = true;
    for (Word t = 0; t < wheel; ++t) {
        if (residues[30 * t % wheel]) allowed.push_back(t);
    }
    assert(allowed.size() == 1512);
    std::vector<Mask> masks;
    masks.reserve(nprimes);
    for (Word k = 0; k < nprimes; ++k) masks.emplace_back(primes[k], columns);
    std::vector<const Bits*> selected(nprimes);
    for (Word i = 0; i < rows; ++i, shifts += nprimes + 1) {
        Word survivors = 0;
        for (const Word base : allowed) {
            const Word row = (base + wheel - shifts[0]) % wheel;
            if (row >= width) continue;
            for (Word k = 0; k < nprimes; ++k) {
                const Word offset = (row + shifts[k+1]) % masks[k].p;
                selected[k] = masks[k].values.data() + offset * columns;
            }
            const Word last = (width - 1 - row) / wheel;
            for (Word word = 0; word <= last / 64; ++word) {
                Bits live = selected[0][word] & selected[1][word] & selected[2][word] &
                            selected[3][word] & selected[4][word] & selected[5][word] &
                            selected[6][word] & selected[7][word];
                for (Word k = 8; live && k < nprimes; ++k) live &= selected[k][word];
                if (word == last / 64) live &= ~Bits(0) >> (63 - last % 64);
                survivors += __builtin_popcountll(live);
            }
        }
        counts[i] = survivors;
    }
}
