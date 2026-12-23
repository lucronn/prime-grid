#include "Fold.h"
#include <iostream>

void output(u32 label, const Words& exp) {
    Fold plan(exp);
    std::cout << label << ' ' << plan.head << ' ' << plan.h << ' '
              << pm1::toDecimal(plan.remainder) << ' '
              << pm1::toDecimal(Fold::seed(plan.head,224)) << ' '
              << pm1::toDecimal(Fold::seed(plan.head+plan.h,224)) << '\n';
}

int main() {
    u32 p;
    while (std::cin >> p) output(p,pm1::stage1Exponent(p,10000));
    // Exercise a final sum of exactly 2^128-1 and both adjacent values.
    for (u32 i = 0; i < 3; ++i) {
        Words exp(453);
        exp.back() = 3072;
        exp[0] = 0xffffffffu - exp.back() - 1 + i;
        exp[1] = exp[2] = exp[3] = 0xffffffffu;
        output(i,exp);
    }
    Words high(453,0xffffffffu);
    high.back() = 4095;
    output(3,high);
}
