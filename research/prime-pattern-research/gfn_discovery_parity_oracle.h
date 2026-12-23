#pragma once

#include <cstdint>

// Exact host reference for the input (C/22+1) times a two-level step.
namespace parity_oracle {
using I = int64_t;
using Wide = __int128;
constexpr int n = 1<<21;
constexpr int r = n/8;
#include "parity_constants.hpp"

inline I first_shape(int i) {
    const I t = i+1;
    if (t<=r) return 7*t-10*r;
    if (t<=2*r) return t-4*r;
    return 2*t-6*r;
}

template<typename Function>
inline auto delayed(Function f, int i) {
    return i<0 ? -f(i+n) : f(i);
}

inline I first_digit(int i) {
    return 484*first_shape(i)+44*delayed(first_shape,i-1)+delayed(first_shape,i-2);
}

inline I triangle(I m, I d) {
    return (m+1)*d*(m+d)+(m+1)*m*(m-1)/6;
}

inline I curved(int i) {
    return triangle(i,1-n/2)-triangle(n-2-i,-n/2);
}

inline Wide fourth_shape(int i) {
    const Wide total = 81*Wide(curved(i))-108*Wide(delayed(curved,i-r))
                     +54*Wide(delayed(curved,i-2*r))-12*Wide(delayed(curved,i-3*r))
                     +delayed(curved,i-4*r);
    return total/4;
}

inline Wide second_coefficient(int i) {
    Wide total = 0;
    for (int k=0; k<=4; ++k)
        total += fourth[k]*delayed(fourth_shape,i-k);
    return total;
}

inline Wide second_digit(int i) {
    return 1452*second_coefficient(i);
}
} // namespace parity_oracle
