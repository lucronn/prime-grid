// Certify the low 16 bits of one natural residue across an entire label strip.
#include <cstddef>
#include <cstdint>

using Wide = unsigned __int128;
constexpr unsigned precision = 112;
constexpr Wide mask = (Wide{1} << precision) - 1;

static Wide unpack(const uint64_t* pair) {
    return (Wide{pair[1]} << 64) | pair[0];
}

// The coefficients are lower bounds in units of 2^-112. Their signs and the
// negative tail of the geometric expansion are included on the Python side.
template<bool cubic>
static size_t strip(const uint64_t* coeffs, size_t count, uint16_t low,
                    uint16_t* output) {
    const Wide linear = unpack(coeffs);
    const Wide quadratic = unpack(coeffs + 2);
    const Wide third = unpack(coeffs + 4);
    auto lower = [&](Wide a) {
        return a * (linear + a * (quadratic + a * third)) - 1;
    };
    Wide value = lower(5);
    Wide delta = lower(11) - value;
    Wide second = lower(17) - lower(11) - delta;
    const Wide third_difference = 6 * 6 * 6 * 6 * third;

    // Forward differences update the polynomial modulo 2^128. If the
    // interval touches the next integer, return the first unresolved label.
    for (size_t j = 0; j < count; ++j) {
        const Wide a = 6 * j + 5;
        Wide width = a + 1;
        if (cubic) width += a * a * (a + 1);
        if ((value & mask) + width > mask) return j;
        output[j] = static_cast<uint16_t>(low - (value >> precision));
        value += delta;
        if (cubic) {
            delta += second;
            second += third_difference;
        }
    }
    return count;
}

extern "C" size_t project(const uint64_t* coeffs, size_t count, uint16_t low,
                          int degree, uint16_t* output) {
    if (degree == 1) return strip<false>(coeffs, count, low, output);
    return strip<true>(coeffs, count, low, output);
}
