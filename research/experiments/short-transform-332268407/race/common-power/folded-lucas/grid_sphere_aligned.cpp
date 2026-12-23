// Reduced-grid benchmark. The included segmented sieve supplies check_marks.
#include "grid_order_new_theta36_circle.cpp"

// x_b and its lift slope are prepared in Python. Enumerate the short lifted box.
// The caller bounds all products by signed 64-bit arithmetic.
extern "C" Word dyadic_marks(Word first, Word step, Index length, Index side,
                            Index modulus, const Word* roots, const Word* slopes,
                            std::uint8_t* marks, Word* visits) {
    const Word last = first + step * (length - 1);
    const Word bound = root(last) / side + 1;
    Word matches = 0;
    *visits = 0;
    std::fill(marks, marks + length, 0);
    for (Index b = 0; b < side; b += 4) {
        const Word x0 = roots[b / 4];
        const Word offset = x0 % side;
        const Word slope = slopes[b / 4];
        Word start = (x0 / side + bound) % modulus;
        for (Word t = 0; t < bound; ++t) {
            const Word y = b + side * t;
            for (Word pos = start; pos < 2 * bound; pos += modulus) {
                ++*visits;
                const auto x = std::int64_t(offset + pos * side) - std::int64_t(bound * side);
                const Word square = x*x + y*y;
                if (square < first || square > last || (square - first) % step != 0)
                    continue;
                ++matches;
                marks[(square - first) / step] ^= 1;
            }
            start = (start + slope) % modulus;
        }
    }
    return matches;
}

extern "C" Word weighted(const std::uint8_t* marks, Index length, Word polynomial) {
    Word value = 0;
    for (Index i = 0; i < length; ++i) {
        const Word high = value >> 47;
        value = (value << 1) ^ (polynomial * high) ^ marks[i];
    }
    return value;
}
