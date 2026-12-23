// Compile once per prime so reduction constants stay visible to the optimizer.
#include "prime_norm_window_wheel_quarticfull.hpp"
#include "prime_norm_window_wheel_quarticcyclic.hpp"
#include <algorithm>
#include <array>

namespace QUARTIC_FIELD {
constexpr int sites = 6*full;

inline Word canonical(int64_t digit) {
    return Word(digit)+(digit < 0 ? p : 0);
}

auto make_plan(int col) {
    Word x = encode(roots[col]), base = encode(bases[col]);
#ifdef QUARTIC_POSITIVE
    return CyclicPlan(18, x, base);
#else
    return Plan(18, true, x, base);
#endif
}

uint64_t apply(const std::vector<int64_t>& digits, std::vector<Word>& result, StageTimes& time) {
    assert(digits.size() == 4*sites && result.size() == 4*sites);
    Stopwatch timer;
    std::vector<Word> projected(sites), transformed(sites);
    std::vector<Pair> work(3*full);
    Word inverse[4][4];
    for (int row = 0; row < 4; ++row)
        for (int col = 0; col < 4; ++col)
            inverse[row][col] = encode(interpolation[row][col]);
    time.setup += timer.lap();

    for (int col = 0; col < 4; ++col) {
        Word x = encode(roots[col]);
#ifdef QUARTIC_RESIDENT
        // The generated field, roots and exponent are fixed for this executable.
        static const std::array plans{make_plan(0), make_plan(1), make_plan(2), make_plan(3)};
        const auto& plan = plans[col];
#else
        const auto plan = make_plan(col);
#endif
        time.setup += timer.lap();
        // A normal input times a Montgomery constant returns a normal residue.
        for (int j = 0; j < sites; ++j) {
            Word current = canonical(digits[3*sites+j]);
            for (int row = 2; row >= 0; --row)
                current = add(mul(current, x), canonical(digits[row*sites+j]));
            projected[j] = current;
        }
        time.project += timer.lap();
#ifdef QUARTIC_POSITIVE
        cyclicChannel(plan, projected, transformed, work);
#else
        channel<true,false>(plan, projected, transformed, work);
#endif
        time.transform += timer.lap();
        std::copy(transformed.begin(), transformed.end(), result.begin()+col*sites);
        time.interpolate += timer.lap();
    }
    time.setup += timer.lap();
    // Reuse the four spectral output planes for the four native coefficient rows.
    for (int j = 0; j < sites; ++j) {
        Word values[4];
        for (int col = 0; col < 4; ++col) values[col] = result[col*sites+j];
        for (int row = 0; row < 4; ++row) {
            Word sum = mul(values[0], inverse[row][0]);
            for (int col = 1; col < 4; ++col)
                sum = add(sum, mul(values[col], inverse[row][col]));
            result[row*sites+j] = sum;
        }
    }
    time.interpolate += timer.lap();
    return p;
}
} // namespace QUARTIC_FIELD
