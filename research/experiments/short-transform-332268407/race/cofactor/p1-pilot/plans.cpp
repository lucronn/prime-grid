// Query PRPLL's production planner on the host without allocating a device.
#include "Pm1.h"
#include "Pm1Bounds.h"
#include <iostream>

int main() {
    u64 p, low, high, buffers;
    while (std::cin >> p >> low >> high >> buffers) {
        const auto bits = pm1::bitLength(pm1::stage1Exponent(p, low));
        if (low == high) {
            std::cout << low << ' ' << high << ' ' << bits << " 0 0 0 0 0 0\n";
            continue;
        }
        const auto choice = pm1::chooseStage2(low, high, buffers);
        if (!choice.D) return 1;
        const auto plan = pm1::planStage2(low,high,choice.D,choice.M);
        const auto count = plan.nNeeded + 2*(plan.kEnd - plan.kBegin);
        std::cout << low << ' ' << high << ' ' << bits << ' ' << plan.D << ' '
                  << plan.M << ' ' << plan.nTable() << ' ' << plan.nPrimes << ' '
                  << plan.nPairs << ' ' << count << '\n';
    }
    return std::cin.eof() ? 0 : 1;
}
