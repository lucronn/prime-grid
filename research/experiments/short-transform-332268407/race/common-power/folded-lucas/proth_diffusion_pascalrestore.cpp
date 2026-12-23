// Evaluate a binary series F(Delta(q)) in place, low coefficients first.
#include <algorithm>
#include <array>
#include <cstdint>
#include <ctime>
#include <iostream>
#include <vector>

using Word = std::uint64_t;
constexpr int block_words = 1024;

void substitute(std::vector<Word>& row) {
    const int size = static_cast<int>(row.size()) * 64;
    std::array<Word, block_words> buffer{};
    for (int step = size / 16; step; step /= 2) {
        // Before this stage the high bits of each exponent are substituted.
        // Delta^step / q^step shifts only by multiples of 8*step.
        Word low_mask = 0;
        if (step < 64) {
            for (int j = 0; j < 64; ++j)
                if (j & step) low_mask |= Word(1) << j;
        }
        std::vector<int> shifts;
        for (int n = 1; 4LL * step * n * (n + 1) < size; ++n)
            shifts.push_back(4 * step * n * (n + 1));

        // Delay writes inside each tile. Descending tiles keep all sources intact.
        for (int end = size / 64; end; ) {
            const int begin = std::max(0, end - block_words);
            std::fill_n(buffer.data(), end - begin, 0);
            for (int shift : shifts) {
                const int words = shift / 64;
                const int bits = shift % 64;
                if (words >= end) break;
                int first = std::max(begin, words);
                if (bits == 0) {
                    for (int j = first; j < end; ++j)
                        buffer[j - begin] ^= row[j - words];
                } else {
                    if (first == words) {
                        buffer[first - begin] ^= row[0] << bits;
                        ++first;
                    }
                    for (int j = first; j < end; ++j)
                        buffer[j - begin] ^= (row[j - words] << bits) |
                                             (row[j - words - 1] >> (64 - bits));
                }
            }
            for (int j = begin; j < end; ++j) {
                if (step < 64) row[j] ^= buffer[j - begin] & low_mask;
                else if ((j * 64) & step) row[j] ^= buffer[j - begin];
            }
            end = begin;
        }
    }
}

int main() {
    // Little-endian packed bytes, one power-of-two row on standard input.
    std::uint32_t exponent = 0;
    if (!std::cin.read(reinterpret_cast<char*>(&exponent), sizeof(exponent)) ||
        exponent < 6 || exponent > 26) return 1;
    const int bytes = 1 << (exponent - 3);
    std::vector<Word> row(bytes / sizeof(Word));
    if (!std::cin.read(reinterpret_cast<char*>(row.data()), bytes)) return 2;
    const auto before = std::clock();
    substitute(row);
    std::cerr << double(std::clock() - before) / CLOCKS_PER_SEC << '\n';
    std::cout.write(reinterpret_cast<const char*>(row.data()), bytes);
    return std::cout ? 0 : 3;
}
