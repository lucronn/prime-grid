#pragma once

// Replay the CUDA digit operations on a CPU using explicit lane neighbors.
// Compare against finish_square, which uses a single signed 128-bit carry.
#include "prime_norm_window_wheel_quarticgmp.hpp"
#include <memory>
#include <stdexcept>

namespace qgpu::carry_detail {

inline void check_warps(const std::vector<S>& data, int top,
                        const std::vector<U>& a, const std::vector<U>& b,
                        U p, U q, int scale, const std::vector<S>& expected, int trit) {
    const auto& small = p < q ? a : b;
    const auto& large = p < q ? b : a;
    const Fields f = p < q ? fields(p,q) : fields(q,p);
    std::vector<S> digits(count);
    auto work = std::make_unique<Scratch>();
    for (unsigned g = 0; g < groups; ++g) {
        unsigned begin = 32*g;
        unsigned block = begin/n;
        Pieces previous{};
        int carry = 0, high = 0;
        bool repair = false;
        for (unsigned j = begin; j < begin+32; ++j) {
            Site site = prepare(data.data(),j%n,top);
            unsigned w = width(j);
            Pieces current = split(f,small[j],large[j],site.parity >> block,
                                   site.correction[block],scale,w,width(j+1));
            S digit;
            int next = balance(current.low+previous.middle+high,w,digit);
            digit += carry;
            digits[j] = digit;
            S half = 1LL << (w-1);
            repair |= digit < -half || digit >= half;
            high = previous.high;
            previous = current;
            carry = next;
        }
        work->edges[g] = {previous.middle+high+carry,previous.high,repair};
    }
    for (unsigned g = 0; g < groups; ++g)
        if (join_one(digits.data(),work.get(),g) && g+1 < groups) work->exceptional = 1;
    int actual = fold(digits.data(),work.get());
    if (actual != trit || digits != expected)
        throw std::runtime_error("warp reconstruction mismatch");
}

} // namespace qgpu::carry_detail
