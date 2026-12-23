// Fixed-point scan for unusually small residues of quadratic grid labels.
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <vector>

using Word = std::uint64_t;
using Wide = unsigned __int128;

#if __BYTE_ORDER__ != __ORDER_LITTLE_ENDIAN__
#error Supply the 96-bit windows in little-endian order.
#endif

// The input has 16 bytes of zero padding. For a positive c, compute the
// fractional part of c/(2^h + sign) in units of 2^-64. Every 96-bit window
// misses less than one unit of 2^-96. Unsigned overflow drops integer parts.
extern "C" Word fraction(const unsigned char *data, std::size_t size,
                         unsigned h, int sign) {
    Wide sum = 0;
    bool subtract = false;
    for (std::size_t pos = h - 96; pos < 8 * size; pos += h) {
        Wide window;
        std::memcpy(&window, data + pos / 8, sizeof(window));
        window >>= pos % 8;
        sum = subtract ? sum - window : sum + window;
        if (sign > 0) {
            subtract = !subtract;
        }
    }
    return static_cast<Word>(sum >> 32);
}

// Coefficient order: 1, i, j, i^2, ij, j^2. First differences in the row
// direction advance all columns using only modular additions.
extern "C" Word closest(const Word *coeff, unsigned rows, unsigned columns) {
    std::vector<Word> values(columns), deltas(columns);
    for (Word j = 0; j < columns; ++j) {
        values[j] = coeff[0] + j * (coeff[2] + j * coeff[5]);
        deltas[j] = coeff[1] + coeff[3] + j * coeff[4];
    }
    const Word change = 2 * coeff[3];
    Word best = Word{1} << 63;
    for (unsigned i = 0; i < rows; ++i) {
        for (unsigned j = 0; j < columns; ++j) {
            Word v = values[j];
            best = std::min(best, std::min(v, -v));
            values[j] += deltas[j];
            deltas[j] += change;
        }
    }
    return best;
}
