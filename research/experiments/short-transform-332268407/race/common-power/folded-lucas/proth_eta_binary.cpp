// Read a low-bit-first trial mask. For each selected label, certify either
// a single isolated parity coefficient or an overlap with a neighbor.
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

using Word = std::uint32_t;
using Wide = std::uint64_t;
using Product = unsigned __int128;
constexpr Word size = 1u << 26;
constexpr Word precision = 58;

// Lower bound for 2^58 log2(h), with error less than 2 units.
static Wide log_code(Word h) {
    const Word exponent = 31 - __builtin_clz(h);
    Wide state = Wide(h) << (63 - exponent);
    Wide code = exponent;
    for (Word j = 0; j < precision; ++j) {
        const Product square = Product(state) * state;
        const Word bit = square >> 127;
        state = square >> (63 + bit);
        code = 2 * code + bit;
    }
    return code;
}

// A common three-term multiplier works with 31 leading bits on each operand.
static Word prefix_position(Word h) {
    const Word exponent = 31 - __builtin_clz(h);
    Wide state = Wide(h) << (31 - exponent);
    Wide code = exponent;
    for (Word j = 0; j < 31; ++j) {
        const Wide square = state * state;
        const Word bit = square >> 63;
        state = square >> (31 + bit);
        code = 2 * code + bit;
    }
    return (code + 4) / 16;
}

struct Grid {
    const Word bits;
    const Wide unit;
    std::vector<Word> positions;
    std::vector<unsigned char> isolated;
    Wide nearest = std::numeric_limits<Wide>::max();
    Word previous = 0;

    explicit Grid(Word depth) : bits(depth), unit(Wide(1) << (precision-depth)), isolated(size/8) {}

    void inspect(Word t, Wide left, Wide center, Wide right) {
        const Wide index = center / unit;
        const Wide rem = center % unit;
        const Wide margin = std::min(rem, unit - rem);
        nearest = std::min(nearest, margin);
        if (margin < 3)
            throw std::runtime_error("unresolved center logarithm");
        // Certify separation even if the other label is outside the mask.
        if (left + 2 > (index - 1)*unit || right <= (index + 2)*unit) {
            // Distinguish a true overlap from an uncertain boundary.
            if (left < (index - 1)*unit && right + 2 > (index + 2)*unit)
                throw std::runtime_error("unresolved neighbor logarithm");
            return;
        }
        if (index <= previous+1 || index >= (Wide(28) << bits))
            throw std::runtime_error("coefficient collision or out of bounds");
        previous = index;
        isolated[t/8] |= 1u << (t%8);
        positions.push_back(index);
    }

    void emit() const {
        const Word count = positions.size();
        if (count == 0) throw std::runtime_error("empty grid");
        std::cout.write(reinterpret_cast<const char*>(&count), sizeof(count));
        std::cout.write(reinterpret_cast<const char*>(isolated.data()), isolated.size());
        std::cout.write(reinterpret_cast<const char*>(positions.data()), count*sizeof(Word));
        std::cerr << "Grid " << bits << " selected " << count << " min margin " << nearest
                  << " first and last coefficient " << positions.front() << ' ' << positions.back() << '\n';
    }
};

int main() try {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    std::vector<unsigned char> mask(size/8);
    if (!std::cin.read(reinterpret_cast<char*>(mask.data()), mask.size()) || std::cin.peek() != EOF)
        throw std::runtime_error("expected one 8 MiB trial mask");
    if (mask[0] & 1) throw std::runtime_error("label zero is excluded");
    const auto start = std::chrono::steady_clock::now();
    Grid narrow(26), full(27);
    std::vector<Word> prefix;
    for (Word t = 1; t < size; ++t) {
        if (!(mask[t/8] >> (t%8) & 1)) continue;
        const Word h = 2+3*t;
        const Wide center = log_code(h);
        const Wide left = log_code(h-3);
        const Wide right = log_code(h+3);
        narrow.inspect(t, left, center, right);
        full.inspect(t, left, center, right);
        const Word index = prefix_position(h);
        // Check the worst-case bin bounds with independent 58-bit logarithms.
        const Wide unit = full.unit;
        if (left + 2 >= (index - 2)*unit || center + 2 >= (index + 1)*unit ||
            center < index*unit - unit/4 ||
            right <= index*unit + (2542*unit)/1000)
            throw std::runtime_error("three-bin isolation failure");
        prefix.push_back(index);
    }
    narrow.emit();
    full.emit();
    std::cout.write(reinterpret_cast<const char*>(prefix.data()), prefix.size()*sizeof(Word));
    if (!std::cout) throw std::runtime_error("output failure");
    std::cerr << "Wall seconds "
              << std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count() << '\n';
} catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
}
