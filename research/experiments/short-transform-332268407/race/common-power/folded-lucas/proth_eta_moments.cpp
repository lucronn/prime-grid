// Stream the 33 rows of the inverse transform, keeping only the requested outputs.
// Standard input is the low-bit-first selection mask. Use --demo or a moments file.
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using Word = std::uint32_t;
using Wide = std::uint64_t;
constexpr Word prime = 69'206'017;
constexpr Word length = prime-1;
constexpr Word rows = 33;
constexpr Word width = 1u << 21;
constexpr Word generator = 5;
constexpr Word positions = 1u << 26;
constexpr Word expected = 5'437'626;
static_assert(rows*width == length);

static Word mul(Word a, Word b) {
    return Wide(a)*b % prime;
}

static Word add(Word a, Word b) {
    return a+b >= prime ? a+b-prime : a+b;
}

static Word sub(Word a, Word b) {
    return a >= b ? a-b : a+prime-b;
}

static Word power(Word a, Word exponent) {
    Word result = 1;
    while (exponent) {
        if (exponent & 1) result = mul(result, a);
        a = mul(a, a);
        exponent >>= 1;
    }
    return result;
}

struct Target {
    Word k;
    Word inverse;
    Word t;
    Word sum;
};

static std::vector<Target> targets() {
    std::vector<unsigned char> mask(positions/8);
    if (!std::cin.read(reinterpret_cast<char*>(mask.data()), mask.size()))
        throw std::runtime_error("missing selection mask");
    const Word base = power(2, 332'192'807);
    const Word offset = add(1, mul(2, base));
    const Word scale = power(mul(3, base), prime-2);
    const Word step = power(generator, prime-2);
    std::vector<Target> wanted;
    wanted.reserve(expected);
    Word x = 1, inverse = 1;
    for (Word e = 0; e < length; ++e) {
        const Word t = mul(sub(x, offset), scale);
        if (t < positions && (mask[t/8] >> (t%8) & 1)) {
            wanted.push_back({e % width, inverse, t, 0});
            mask[t/8] ^= 1u << (t%8);
        }
        x = mul(x, generator);
        inverse = mul(inverse, step);
    }
    if (wanted.size() != expected || std::any_of(mask.begin(), mask.end(),
                                                 [](unsigned char byte){return byte != 0;}))
        throw std::runtime_error("incomplete coverage of the selected labels");
    return wanted;
}

// Unnormalized negative-sign DFT at g^33.
static void transform(std::vector<Word>& values, const std::vector<Word>& roots) {
    for (Word i = 1, j = 0; i < width; ++i) {
        Word bit = width/2;
        while (j & bit) {
            j ^= bit;
            bit >>= 1;
        }
        j ^= bit;
        if (i < j) std::swap(values[i], values[j]);
    }
    for (Word half = 1; half < width; half *= 2) {
        const Word stride = width/(2*half);
        for (Word start = 0; start < width; start += 2*half) {
            for (Word i = 0; i < half; ++i) {
                const Word left = values[start+i];
                const Word right = mul(values[start+half+i], roots[i*stride]);
                values[start+i] = add(left, right);
                values[start+half+i] = sub(left, right);
            }
        }
    }
}

// A synthetic nonzero polynomial on the entire multiplicative group, with
// three entries removed at chosen labels. These zeros are test fixtures.
constexpr std::array<Word, 3> holes = {9, 33'554'444, 67'108'855};
constexpr std::array<Word, 3> missing = {52'843'824, 24'939'379, 61'522'456};

static Word polynomial(Word x) {
    return add(x, mul(generator, power(x, 995)));
}

static void synthetic_row(Word s, std::vector<Word>& values) {
    std::fill(values.begin(), values.end(), 0);
    for (const auto x : missing) {
        const Word ratio = power(x, rows);
        Word term = mul(polynomial(x), power(x, s));
        for (auto& y : values) {
            y = sub(y, term);
            term = mul(term, ratio);
        }
    }
    // Summing each monomial over the nonzero field elements gives -1
    // when its exponent is a multiple of length, and zero otherwise.
    for (Word degree : {1u, 995u}) {
        Word index = length-degree;
        if (index % rows == s) {
            auto& y = values[index/rows];
            y = sub(y, degree == 1 ? 1 : generator);
        }
    }
}

int main(int argc, char** argv) try {
    if (argc != 2) throw std::runtime_error("expected --demo or a moments file");
    const bool demo = std::string(argv[1]) == "--demo";
    std::ifstream input;
    if (!demo) input.open(argv[1], std::ios::binary);
    const auto start = std::chrono::steady_clock::now();
    auto wanted = targets();
    const Word root = power(generator, length-rows);
    std::vector<Word> roots(width/2, 1);
    for (Word i = 1; i < roots.size(); ++i) roots[i] = mul(roots[i-1], root);
    std::vector<Word> values(width);
    for (int s = rows-1; s >= 0; --s) {
        if (demo) {
            synthetic_row(s, values);
        } else {
            if (!input.read(reinterpret_cast<char*>(values.data()), width*sizeof(Word)))
                throw std::runtime_error("missing moment data");
            if (std::any_of(values.begin(), values.end(), [](Word y){return y >= prime;}))
                throw std::runtime_error("moment outside the field");
        }
        transform(values, roots);
        for (auto& output : wanted)
            output.sum = add(mul(output.sum, output.inverse), values[output.k]);
    }
    if (!demo && input.peek() != EOF) throw std::runtime_error("extra moment data");
    Word zeros = 0;
    for (const auto& output : wanted) {
        const Word value = sub(0, output.sum);  // 1/(p-1) = -1.
        if (demo) {
            const Word x = add(1, mul(47'164'074, 2+3*output.t));
            const bool removed = std::find(holes.begin(), holes.end(), output.t) != holes.end();
            if (value != (removed ? 0 : polynomial(x)))
                throw std::runtime_error("incorrect synthetic value");
        }
        if (!value) {
            ++zeros;
            std::cout << output.t << '\n';
        }
    }
    if (demo && zeros != holes.size()) throw std::runtime_error("wrong zero count");
    const auto stop = std::chrono::steady_clock::now();
    std::cerr << "Decoded " << wanted.size() << " labels with " << zeros << " zeros in "
              << std::chrono::duration<double>(stop-start).count() << " seconds\n";
} catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
}
