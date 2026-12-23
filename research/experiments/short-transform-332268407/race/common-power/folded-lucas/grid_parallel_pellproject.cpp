// Sum the three field weights of two disjoint sets of Proth indices.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using Word = std::uint32_t;
using Mask = std::vector<std::uint8_t>;
constexpr Word count = 1u << 26;
constexpr Word prime = (1u << 31) - 1;
constexpr Word order = prime / 2;
constexpr Word polynomial = 1073948847;  // FLINT's degree-30 binary Conway polynomial.
using Readings = std::array<Word, 3>;

Word advance(Word value) {
    return (value << 1) ^ ((0u - (value >> 29)) & polynomial);
}

Word multiply(Word a, Word b) {
    Word product = 0;
    while (b) {
        product ^= (0u - (b & 1)) & a;
        b >>= 1;
        a = advance(a);
    }
    return product;
}

Word power(Word base, Word exponent) {
    Word result = 1;
    while (exponent) {
        if (exponent & 1) result = multiply(result, base);
        base = multiply(base, base);
        exponent >>= 1;
    }
    return result;
}

Readings weights(Word tag) {
    Word square = multiply(tag, tag);
    Word cube = multiply(square, tag);
    return {tag, cube, multiply(cube, square)};
}

struct Panel {
    Mask selected = Mask(count / 8);
    Mask band = Mask(count / 8);
    std::array<Readings, 2> sums{};
    std::array<Word, 2> sizes{};

    int group(Word address) const {
        Word index = address - 1;
        Word bit = 1u << (index % 8);
        if (selected[index / 8] & bit) return 0;
        if (band[index / 8] & bit) return 1;
        return -1;
    }

    void read() {
        for (Mask* mask : {&selected, &band}) {
            std::cin.read(reinterpret_cast<char*>(mask->data()), mask->size());
            if (!std::cin) throw std::runtime_error("Truncated mask");
        }
        for (Word j = 0; j < count / 8; ++j) {
            assert((selected[j] & band[j]) == 0);
        }
        assert(group(count) < 0);  // The rotation filter uses addresses strictly below count.
    }
};

void rotated(Panel& panel, const std::vector<Word>& wanted) {
    // One representative of every orbit under cyclic rotations of a 31-bit word.
    std::array<std::array<Readings, 31>, 2> columns{};
    std::array<std::vector<Word>, 31> targets{};
    for (Word root : wanted) {
        Word correction = power(2, 14 * (order / 31));
        for (auto& column : targets) {
            column.push_back(root);
            root = multiply(root, correction);
        }
    }
    Readings row{1, 1, 1};
    Word value = 1;
    for (Word i = 0; i < order / 31; ++i) {
        std::uint64_t twice = value | (std::uint64_t(value) << 31);
        std::uint64_t changes = twice ^ (twice >> 1);
        std::uint64_t pairs = changes | (changes >> 1);
        Word starts = ~(pairs | (pairs >> 2)) & prime;
        while (starts) {
            int s = __builtin_ctz(starts);
            starts &= starts - 1;
            int shift = (s + 5) % 31;
            Word r = (twice >> shift) & prime;
            Word address = std::min(r, prime - r);
            assert(address > 0 && address < count);
            int g = panel.group(address);
            if (g < 0) continue;
            if (g == 0 && !wanted.empty()) {
                const auto& column = targets[shift];
                if (std::find(column.begin(), column.end(), row[0]) != column.end()) {
                    std::cout << "position " << address - 1 << '\n';
                }
            }
            ++panel.sizes[g];
            for (int k = 0; k < 3; ++k) columns[g][shift][k] ^= row[k];
        }
        value = std::uint64_t(value) * 7 % prime;
        row[0] = advance(row[0]);
        row[1] = advance(advance(advance(row[1])));
        for (int k = 0; k < 5; ++k) row[2] = advance(row[2]);
    }
    assert(value == prime - (1u << 20));
    // A right rotation multiplies the residue by 2^(-1). 20 * 14 = 1 mod 31.
    Word step = power(2, (31 - 14) * (order / 31));
    Word tag = 1;
    for (int shift = 0; shift < 31; ++shift) {
        auto w = weights(tag);
        for (int g = 0; g < 2; ++g) {
            for (int k = 0; k < 3; ++k) panel.sums[g][k] ^= multiply(columns[g][shift][k], w[k]);
        }
        tag = multiply(tag, step);
    }
    assert(tag == 1);
}

void direct(Panel& panel) {
    // Reference pass, with no rotation grouping or skipping of runs.
    Word value = 1, tag = 1;
    for (Word i = 0; i < order; ++i) {
        Word address = std::min(value, prime - value);
        if (address <= count) {
            int g = panel.group(address);
            if (g >= 0) {
                auto w = weights(tag);
                ++panel.sizes[g];
                for (int k = 0; k < 3; ++k) panel.sums[g][k] ^= w[k];
            }
        }
        value = std::uint64_t(value) * 7 % prime;
        tag = advance(tag);
    }
    assert(value == prime - 1 && tag == 1);
}

int main(int argc, char** argv) {
    Panel panel;
    panel.read();
    if (argc == 2 && std::string(argv[1]) == "--direct") {
        direct(panel);
    } else {
        if (argc > 4) return 2;
        std::vector<Word> wanted;
        for (int i = 1; i < argc; ++i) {
            unsigned long root = std::stoul(argv[i]);
            if (root == 0 || root > order) return 2;
            wanted.push_back(static_cast<Word>(root));
        }
        rotated(panel, wanted);
    }
    for (int g = 0; g < 2; ++g) {
        std::cout << panel.sizes[g];
        for (Word value : panel.sums[g]) std::cout << ' ' << value;
        std::cout << '\n';
    }
}
