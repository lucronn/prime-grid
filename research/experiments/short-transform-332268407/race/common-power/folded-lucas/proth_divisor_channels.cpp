// Verify the least positive n_j mod p_i for every absent label bit.
// The two products use independent reductions, one exact and one bounded.
#include <array>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

using Word = std::uint64_t;
using Wide = unsigned __int128;
constexpr unsigned width = 26;
constexpr unsigned side = 1 << (width/2);
using Mask = std::vector<std::uint8_t>;

static Word high(Wide x) {
    return Word(x >> 64);
}

static Word read_word() {
    Word x;
    if (!std::cin.read(reinterpret_cast<char*>(&x), sizeof x))
        throw std::runtime_error("missing table data");
    return x;
}

static Wide read_wide() {
    Wide lo = read_word();
    return lo | (Wide(read_word()) << 64);
}

// Cancel one limb at a time. The input a already contains 2^128 mod p.
// All partial quotients fit since a,b < p < 2^125.
static Wide montgomery(Wide a, Wide b, Wide p, Word inverse) {
    Wide carry = 0;
    for (int i = 0; i < 2; ++i) {
        Word digit = Word(b);
        Wide low = Wide(Word(a))*digit + carry;
        Word multiple = Word(low)*inverse;
        Wide correction = Wide(Word(p))*multiple;
        if (Word(low+correction) != 0) throw std::logic_error("bad inverse");
        carry = Wide(high(a))*digit + Wide(high(p))*multiple
                + high(low) + high(correction) + (Word(low) != 0);
        b >>= 64;
    }
    return carry >= p ? carry-p : carry;
}

struct Fraction {
    Word lo, mid, hi;

    // Lower estimate of 2^64 times the fractional part of a*b/p.
    // Omitted terms and truncation sum to less than four units.
    Word bucket(Wide b) const {
        return hi*Word(b) + mid*high(b)
             + high(Wide(mid)*Word(b)) + high(Wide(lo)*high(b));
    }
};

static void check_channel(unsigned i, const Mask& mask) {
    Wide p = read_wide();
    Word inverse = read_word();
    std::array<Wide, side> left, right;
    std::array<Fraction, side> scaled;
    for (unsigned j = 0; j < side; ++j) {
        left[j] = read_wide();
        scaled[j] = {read_word(), read_word(), read_word()};
        right[j] = read_wide();
    }

    Wide best = p;
    Word lower = std::numeric_limits<Word>::max();
    unsigned position = 0, checked = 0;
    for (unsigned byte = 0; byte < mask.size(); ++byte) {
        for (unsigned bits = mask[byte]; bits; bits &= bits-1) {
            unsigned j = 8*byte + __builtin_ctz(bits);
            if (j & (1u << i)) continue;
            ++checked;
            unsigned row = j % side;
            Wide b = right[j / side];
            Wide value = montgomery(left[row], b, p, inverse)+1;
            if (value == p) throw std::logic_error("multiplier divides product");
            if (value < best) {
                best = value;
                position = j;
            }
            Word estimate = scaled[row].bucket(b);
            if (estimate > std::numeric_limits<Word>::max()-4)
                throw std::logic_error("ambiguous fixed-point wrap");
            if (estimate < lower) lower = estimate;
        }
    }
    std::cout << i << ' ' << checked << ' ' << position << ' '
              << high(best) << ' ' << Word(best) << ' ' << lower << '\n';
}

int main() {
    Mask mask(1u << (width-3));
    if (!std::cin.read(reinterpret_cast<char*>(mask.data()), mask.size())) return 2;
    for (unsigned i = 0; i < width; ++i) check_channel(i, mask);
    return 0;
}
