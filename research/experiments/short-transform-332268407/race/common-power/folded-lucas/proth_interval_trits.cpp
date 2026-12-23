// First 25-trit jump on the complete interval, with public seed T = Y/10.
// All inputs fit in two base-R digits. Report nested trit matches.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>

using Word = std::uint64_t;
using Wide = __uint128_t;
constexpr Word R = 847288609443ULL;  // 3^25
constexpr Word Q = R / 3;
constexpr Word block_size = 1024;

Word multiply(Word a, Word b) {
    return Wide(a) * b % R;
}

Word inverse(Word d) {
    // d = 1 (mod 3). Five Hensel steps give at least 32 correct trits.
    Word value = 1;
    for (int i = 0; i < 5; ++i)
        value = multiply(value, R + 2 - multiply(value, d));
    return value;
}

int main() {
    Word size, y0, y1, v0, v1;
    if (!(std::cin >> size >> y0 >> y1 >> v0 >> v1)) return 1;
    if (size > (1 << 23) || std::max({y0, y1, v0, v1}) >= R || y0 % 3 != 2) return 2;
    std::array<Word, 25> counts{}, sums{};
    std::array<Word, block_size + 1> prefix{};
    prefix[0] = 1;
    for (Word first = 0; first < size; first += block_size) {
        const Word length = std::min(block_size, size - first);
        for (Word i = 0; i < length; ++i) {
            const Word d = y0 + 6 * (first + i) + 5;
            prefix[i + 1] = multiply(prefix[i], d);
        }
        Word back = inverse(prefix[length]);
        for (Word i = length; i-- > 0;) {
            const Word j = first + i;
            const Word label = 6 * j + 5;
            const Word d = y0 + label;
            const Word numerator = v0 + 2 * label;
            const Word a = multiply(multiply(back, prefix[i]), numerator);
            back = multiply(back, d);
            const Word w = (a + Q - 1) % Q;
            const Word carry = a + w >= R;
            // Twice R^2 keeps the subtraction positive even when d exceeds R.
            const Word borrow = (2 * Wide(R) * R + numerator - Wide(d) * a) / R;
            const Wide shifted = Wide(R) * R + v1 + borrow - Wide(y1) * a
                                 + Wide(d) * (a + carry);
            Word target = shifted % Q;
            for (int matched = 1; matched <= 24 && target % 3 == 0; ++matched) {
                ++counts[matched];
                sums[matched] += j;
                target /= 3;
            }
        }
        if (back != 1) return 3;
    }
    for (int i = 1; i <= 24; ++i)
        std::cout << i << ' ' << counts[i] << ' ' << sums[i] << '\n';
}
