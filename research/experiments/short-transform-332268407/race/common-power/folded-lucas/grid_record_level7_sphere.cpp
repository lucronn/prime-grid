// Propagate the parity of all sphere paths, packed by log_5(y).
#include <algorithm>
#include <cstdint>
#include <vector>

namespace {
using Word = std::uint64_t;
constexpr int colors = 56;

void rotate(const Word* src, Word* dest, int words, int shift) {
    const int whole = shift / 64;
    const int partial = shift % 64;
    if (!partial) {
        std::copy_n(src, words - whole, dest + whole);
        std::copy_n(src + (words - whole), whole, dest);
        return;
    }
    Word previous = src[words - 1];
    for (int i = 0; i < words; ++i) {
        const Word current = src[i];
        dest[(i + whole) & (words - 1)] =
            (current << partial) | (previous >> (64 - partial));
        previous = current;
    }
}
}

// The Python driver verifies the two preimages of each destination and
// supplies one edge per destination. Their weights differ by a half turn.
extern "C" int evolve(int width, int first, int checkpoint, const int* edges,
                      const int* permutations, const int* z_row, const int* z_shift,
                      Word* seed, Word* rows) {
    if (width < 128 || (width & (width - 1)) || checkpoint < first) return -1;
    const int words = width / 64;
    const int stride = words * colors;
    const int half = width / 4;
    const int size = 2 * half * stride;
    std::vector<Word> state(seed, seed + size), next(size), reference(size);
    std::vector<Word> merged(stride), buffer(words);
    for (int depth = first; depth <= checkpoint + width; ++depth) {
        if (depth == checkpoint) reference = state;
        if (depth == checkpoint + width) return state == reference;

        // Both slopes also have the same value of z/y. Collect all
        // colors by their last coordinate before rotating to log_5(z).
        Word* output = rows + depth * 7 * words;
        for (int i = 0; i < half; ++i) {
            const Word* low = state.data() + i * stride;
            const Word* high = low + half * stride;
            std::fill_n(merged.data(), 7 * words, 0);
            for (int c = 0; c < colors; ++c) {
                Word* row = merged.data() + z_row[c] * words;
                for (int j = 0; j < words; ++j)
                    row[j] ^= low[c * words + j] ^ high[c * words + j];
            }
            for (int c = 0; c < 7; ++c) {
                rotate(merged.data() + c * words, buffer.data(), words, z_shift[i]);
                for (int j = 0; j < words; ++j)
                    output[c * words + j] ^= buffer[j];
            }

            for (int c = 0; c < colors; ++c) {
                const int offset = c * words;
                for (int j = 0; j < words; ++j)
                    merged[offset + j] = low[offset + j] ^ high[offset + (j ^ (words / 2))];
            }
            for (int branch = 0; branch < 2; ++branch) {
                const int* edge = edges + 4 * i + 2 * branch;
                Word* target = next.data() + edge[0] * stride;
                const int* perm = permutations + branch * colors;
                for (int c = 0; c < colors; ++c)
                    rotate(merged.data() + c * words, target + perm[c] * words, words, edge[1]);
            }
        }
        state.swap(next);
    }
    return -1;
}
