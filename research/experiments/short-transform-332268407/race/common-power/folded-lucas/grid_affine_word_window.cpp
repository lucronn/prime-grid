// The four low coefficients of the folded, weighted square, before carries.
#include <algorithm>
#include <cstddef>
#include <cstdint>

extern "C" int square_window(std::size_t size, int base, std::size_t shift,
                             const std::int32_t* digits, std::uint64_t* magnitudes,
                             int* signs) {
    if (!digits || !magnitudes || !signs || size < 64 || size > (1u << 24) ||
        (size & (size-1)) || base < 8 || base > 1048568 || (base & 1) ||
        !shift || shift > size/2 || shift%32) return -1;
    auto gap = [=](std::size_t i) { return (0-i*shift) & (size-1); };
    for (std::size_t i = 0; i < size; ++i) {
        const int limit = (base << (gap(i) < shift))/2+3;
        if (digits[i] < -limit || digits[i] > limit) return -2;
    }
    for (std::size_t i = 0; i < 4; ++i) {
        const auto threshold = gap(i);
        auto term = [&](std::size_t j, std::size_t k) {
            const auto product = std::int64_t(digits[j])*digits[k];
            return gap(j) > threshold ? 2*product : product;
        };
        __int128 total = 0;
        for (std::size_t j = 0; j <= i; ++j) total += term(j, i-j);
        // Count each unordered wrapped pair twice, except for a diagonal.
        const auto stop = (size+i+1)/2;
        for (std::size_t start = i+1; start < stop; ) {
            // Each term is below 2^41, so each partial sum fits in int64.
            const auto end = std::min(start+(1u << 19), stop);
            std::int64_t partial = 0;
            for (auto j = start; j < end; ++j) partial += term(j, size+i-j);
            total -= 2*partial;
            start = end;
        }
        if (i%2 == 0) total -= term(stop, stop);
        // The signed total can exceed int64, but 4*size*(base/2+3)^2 < 2^64.
        signs[i] = total < 0 ? -1 : 1;
        magnitudes[i] = std::uint64_t(total < 0 ? -total : total);
    }
    return 0;
}
